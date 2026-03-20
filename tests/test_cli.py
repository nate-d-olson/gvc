from __future__ import annotations

import contextlib
import io
import json
import os
import signal
import subprocess
import tempfile
import time
import unittest
from unittest import mock
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sv_curation_cli.cli import build_audit, main, read_json, read_jsonl, write_jsonl


FIXTURES = Path(__file__).parent / "fixtures"


def make_fake_igv(script_path: Path) -> None:
    script_path.write_text(
        """#!/usr/bin/env python3
import pathlib
import sys

batch = None
for i, arg in enumerate(sys.argv):
    if arg == '-b' and i + 1 < len(sys.argv):
        batch = pathlib.Path(sys.argv[i + 1])
        break
if batch is None:
    print('missing -b', file=sys.stderr)
    sys.exit(2)

snapshot_dir = pathlib.Path('.')
snapshot_names = []
for line in batch.read_text(encoding='utf-8').splitlines():
    line = line.strip()
    if line.startswith('snapshotDirectory '):
        snapshot_dir = pathlib.Path(line.split(' ', 1)[1])
    if line.startswith('snapshot '):
        snapshot_names.append(line.split(' ', 1)[1].strip())

if not snapshot_names:
    print('missing snapshot command', file=sys.stderr)
    sys.exit(3)

snapshot_dir.mkdir(parents=True, exist_ok=True)
for snapshot_name in snapshot_names:
    out = snapshot_dir / snapshot_name
    out.write_bytes(b'fake-png')
    print(f'wrote {out}')
sys.exit(0)
""",
        encoding="utf-8",
    )
    script_path.chmod(0o755)


def make_fake_codex(script_path: Path) -> None:
    script_path.write_text(
        """#!/usr/bin/env python3
import json
import os
import pathlib
import sys
import time

args = sys.argv[1:]
output_path = None
schema_path = None
images = []
i = 0
while i < len(args):
    arg = args[i]
    if arg in {'-o', '--output-last-message'} and i + 1 < len(args):
        output_path = pathlib.Path(args[i + 1])
        i += 2
        continue
    if arg == '--output-schema' and i + 1 < len(args):
        schema_path = pathlib.Path(args[i + 1])
        i += 2
        continue
    if arg in {'-i', '--image'} and i + 1 < len(args):
        images.append(args[i + 1])
        i += 2
        continue
    i += 1

prompt = sys.stdin.read()
if output_path is None:
    print('missing output path', file=sys.stderr)
    sys.exit(2)
if schema_path is None or not schema_path.exists():
    print('missing schema path', file=sys.stderr)
    sys.exit(3)

sleep_sec = float(os.getenv('FAKE_CODEX_SLEEP_SEC', '0') or '0')
if sleep_sec > 0:
    time.sleep(sleep_sec)

fail_once_file = os.getenv('FAKE_CODEX_FAIL_ONCE_FILE')
if fail_once_file:
    marker = pathlib.Path(fail_once_file)
    if not marker.exists():
        marker.write_text('failed-once', encoding='utf-8')
        print('intentional fail-once', file=sys.stderr)
        sys.exit(9)

result = {
    'decision': 'benchmark_correct',
    'ref_panel_assessment': 'Mock Codex ref-panel assessment grounded in the labeled reference-space evidence.',
    'mat_panel_assessment': 'Mock Codex maternal-panel assessment grounded in the labeled assembly-space evidence.',
    'pat_panel_assessment': 'Mock Codex paternal-panel assessment grounded in the labeled assembly-space evidence.',
    'rationale_text': 'Mock Codex rationale grounded in the labeled evidence bundle for this test case.',
    'evidence_summary': 'Mock Codex summary based on attached ref mat and pat evidence images.',
    'confidence_note': 'medium',
}
output_path.write_text(json.dumps(result), encoding='utf-8')

log_path = os.getenv('FAKE_CODEX_LOG')
if log_path:
    pathlib.Path(log_path).write_text(
        json.dumps(
            {
                'argv': args,
                'images': images,
                'prompt': prompt,
            }
        ),
        encoding='utf-8',
    )
sys.exit(0)
""",
        encoding="utf-8",
    )
    script_path.chmod(0o755)


def write_session_with_genome(src_path: Path, dst_path: Path, genome: str) -> None:
    root = ET.parse(src_path).getroot()
    root.attrib["genome"] = genome
    ET.ElementTree(root).write(dst_path, encoding="utf-8", xml_declaration=False)


class FakeOpenAIResponse:
    def __init__(self, *, response_id: str, status: str, output_text: str = "", error: dict | None = None) -> None:
        self.id = response_id
        self.status = status
        self.output_text = output_text
        self.error = error
        self.incomplete_details = None


class FakeResponsesApi:
    def __init__(
        self,
        *,
        create_response: FakeOpenAIResponse | None = None,
        retrieve_responses: dict[str, list[FakeOpenAIResponse]] | None = None,
    ) -> None:
        self.create_response = create_response
        self.retrieve_responses = retrieve_responses or {}
        self.create_calls: list[dict] = []
        self.retrieve_calls: list[str] = []

    def create(self, **kwargs):
        self.create_calls.append(kwargs)
        if self.create_response is None:
            raise AssertionError("unexpected create() call")
        return self.create_response

    def retrieve(self, response_id: str):
        self.retrieve_calls.append(response_id)
        queue = self.retrieve_responses.get(response_id)
        if not queue:
            raise AssertionError(f"unexpected retrieve() call for {response_id}")
        if len(queue) > 1:
            return queue.pop(0)
        return queue[0]


class FakeOpenAIClient:
    def __init__(self, responses_api: FakeResponsesApi) -> None:
        self.responses = responses_api


class CliTestCase(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.tmpdir = Path(self.tmp.name)
        self.runs_dir = self.tmpdir / "runs"
        self.out_dir = self.tmpdir / "exports"
        self.fake_igv = self.tmpdir / "fake_igv.py"
        self.fake_codex = self.tmpdir / "fake_codex.py"
        make_fake_igv(self.fake_igv)
        make_fake_codex(self.fake_codex)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _import_run_with_tsv(self, run_id: str, session_fixture: str, tsv_path: Path) -> Path:
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                run_id,
                "--sampled-tsv",
                str(tsv_path),
                "--ref-session",
                str(FIXTURES / session_fixture),
                "--mat-session",
                str(FIXTURES / session_fixture),
                "--pat-session",
                str(FIXTURES / session_fixture),
            ]
        )
        self.assertEqual(code, 0)
        return self.runs_dir / run_id

    def _import_run(self, run_id: str, session_fixture: str) -> Path:
        return self._import_run_with_tsv(run_id, session_fixture, FIXTURES / "sample_sv.tsv")

    def test_import_rejects_missing_columns(self) -> None:
        bad_tsv = self.tmpdir / "bad.tsv"
        bad_tsv.write_text("CHROM\tPOS\nchr1\t10\n", encoding="utf-8")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "bad_run",
                "--sampled-tsv",
                str(bad_tsv),
                "--ref-session",
                str(FIXTURES / "sample_session_with_element.xml"),
                "--mat-session",
                str(FIXTURES / "sample_session_with_element.xml"),
                "--pat-session",
                str(FIXTURES / "sample_session_with_element.xml"),
            ]
        )
        self.assertEqual(code, 2)

    def test_import_rejects_unresolved_local_bam_paths(self) -> None:
        bad_session = self.tmpdir / "bad_session.xml"
        bad_session.write_text(
            """<Session genome="hg38" version="8">
  <Resources>
    <Resource path="/not/a/real/path/HG002_PacBio-HiFi-Revio_48x.bam" type="bam" />
  </Resources>
  <Panel name="DataPanel">
    <Track clazz="org.broad.igv.sam.AlignmentTrack" id="/not/a/real/path/HG002_PacBio-HiFi-Revio_48x.bam" name="HG002 PacBio HiFi 48X" />
  </Panel>
</Session>
""",
            encoding="utf-8",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "bad_paths",
                "--sampled-tsv",
                str(FIXTURES / "sample_sv.tsv"),
                "--ref-session",
                str(bad_session),
                "--mat-session",
                str(bad_session),
                "--pat-session",
                str(bad_session),
            ]
        )
        self.assertEqual(code, 2)

    def test_import_rejects_assembly_loci_with_hg38_mat_pat_sessions(self) -> None:
        assembly_tsv = self.tmpdir / "assembly.tsv"
        assembly_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "comparison\tnonTR\tINS\tchr1\t1000\t1200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr1\t999\t1200\t"
                "chr1_MATERNAL\t2000\t2200\tchr1_PATERNAL\t3000\t3200\n"
            ),
            encoding="utf-8",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "assembly_bad",
                "--sampled-tsv",
                str(assembly_tsv),
                "--ref-session",
                str(FIXTURES / "sample_session_pacbio_only.xml"),
                "--mat-session",
                str(FIXTURES / "sample_session_pacbio_only.xml"),
                "--pat-session",
                str(FIXTURES / "sample_session_pacbio_only.xml"),
            ]
        )
        self.assertEqual(code, 2)

    def test_import_allows_shared_assembly_session_for_mat_and_pat(self) -> None:
        assembly_tsv = self.tmpdir / "assembly_shared.tsv"
        assembly_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "comparison\tnonTR\tINS\tchr1\t1000\t1200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr1\t999\t1200\t"
                "chr1_MATERNAL\t2000\t2200\tchr1_PATERNAL\t3000\t3200\n"
            ),
            encoding="utf-8",
        )
        shared_session = self.tmpdir / "shared_assembly_session.xml"
        write_session_with_genome(
            FIXTURES / "sample_session_pacbio_only.xml",
            shared_session,
            "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "assembly_shared",
                "--sampled-tsv",
                str(assembly_tsv),
                "--ref-session",
                str(FIXTURES / "sample_session_pacbio_only.xml"),
                "--mat-session",
                str(shared_session),
                "--pat-session",
                str(shared_session),
            ]
        )
        self.assertEqual(code, 0)

    def test_render_uses_view_specific_session_genomes_for_mat_and_pat(self) -> None:
        assembly_tsv = self.tmpdir / "assembly_ok.tsv"
        assembly_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "comparison\tnonTR\tINS\tchr1\t1000\t1200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr1\t999\t1200\t"
                "chr1_MATERNAL\t2000\t2200\tchr1_PATERNAL\t3000\t3200\n"
            ),
            encoding="utf-8",
        )
        mat_session = self.tmpdir / "mat_session.xml"
        pat_session = self.tmpdir / "pat_session.xml"
        write_session_with_genome(FIXTURES / "sample_session_pacbio_only.xml", mat_session, "hg002v1.1.mat_Y_EBV_MT")
        write_session_with_genome(FIXTURES / "sample_session_pacbio_only.xml", pat_session, "hg002v1.1.pat_X_EBV_MT")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "assembly_good",
                "--sampled-tsv",
                str(assembly_tsv),
                "--ref-session",
                str(FIXTURES / "sample_session_pacbio_only.xml"),
                "--mat-session",
                str(mat_session),
                "--pat-session",
                str(pat_session),
            ]
        )
        self.assertEqual(code, 0)

        run_dir = self.runs_dir / "assembly_good"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "assembly_good",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        mat_batch = (run_dir / "artifacts" / "batch_scripts" / "mat_pacbio.batch.txt").read_text(encoding="utf-8")
        pat_batch = (run_dir / "artifacts" / "batch_scripts" / "pat_pacbio.batch.txt").read_text(encoding="utf-8")
        self.assertIn("genome hg002v1.1.mat_Y_EBV_MT", mat_batch)
        self.assertIn("goto chr1_MATERNAL:2001-2200", mat_batch)
        self.assertNotIn("genome hg38", mat_batch)
        self.assertIn("genome hg002v1.1.pat_X_EBV_MT", pat_batch)
        self.assertIn("goto chr1_PATERNAL:3001-3200", pat_batch)
        self.assertNotIn("genome hg38", pat_batch)

    def test_render_pacbio_core_creates_required_snapshots(self) -> None:
        run_dir = self._import_run("render_ok", "sample_session_with_element.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "render_ok",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertTrue(cases)
        derived = run_dir / "derived_sessions" / "ref_pacbio.xml"
        xml_text = derived.read_text(encoding="utf-8")
        self.assertIn("PacBio-HiFi-Revio", xml_text)
        self.assertNotIn("Element-LngInsert", xml_text)
        for case in cases:
            self.assertEqual(case["evidence"]["render"]["status"], "complete")
            for key in ["ref_pacbio", "mat_pacbio", "pat_pacbio"]:
                path = Path(case["evidence"]["artifacts"][key])
                self.assertTrue(path.exists(), f"missing {path}")

    def test_render_include_element_missing_sets_flag_and_continues(self) -> None:
        run_dir = self._import_run("missing_element", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "missing_element",
                "--profile",
                "pacbio-core",
                "--include-element-long",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        for case in cases:
            self.assertEqual(case["evidence"]["render"]["status"], "complete")
            self.assertTrue(case["evidence"]["evidence_flags"]["element_missing"])

    def test_render_tech_evidence_only_drops_variant_and_context_tracks(self) -> None:
        run_dir = self._import_run("tech_evidence_only", "sample_session_manifest.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "tech_evidence_only",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
                "--tech-evidence-only",
            ]
        )
        self.assertEqual(code, 0)

        root = ET.parse(run_dir / "derived_sessions" / "ref_pacbio.xml").getroot()
        tracks = root.findall("./Panel/Track")
        classes = {track.attrib.get("clazz", "") for track in tracks}
        self.assertIn("org.broad.igv.sam.AlignmentTrack", classes)
        self.assertIn("org.broad.igv.sam.CoverageTrack", classes)
        self.assertIn("org.broad.igv.track.SequenceTrack", classes)
        self.assertTrue(all("VariantTrack" not in clazz for clazz in classes))
        self.assertTrue(all("FeatureTrack" not in clazz for clazz in classes))
        self.assertTrue(root.findall("Panel"))
        self.assertTrue(all(panel.findall("Track") for panel in root.findall("Panel")))
        self.assertIsNone(root.find("PanelLayout"))

        run_doc = read_json(run_dir / "run.json")
        render_summary = run_doc["state"]["render"]["summary"]
        self.assertEqual(render_summary["track_mode"], "tech_evidence_only")

    def test_render_uses_session_manifest_blueprints_when_present(self) -> None:
        manifest_path = ROOT / "docs" / "hg002_q100_sources.draft.yaml"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "manifest_render",
                "--sampled-tsv",
                str(FIXTURES / "sample_sv.tsv"),
                "--ref-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--mat-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--pat-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--session-manifest",
                str(manifest_path),
            ]
        )
        self.assertEqual(code, 0)

        run_dir = self.runs_dir / "manifest_render"
        run_doc = read_json(run_dir / "run.json")
        self.assertTrue(run_doc["inputs"]["session_manifest"])
        self.assertTrue(Path(run_doc["inputs"]["session_manifest"]).exists())

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "manifest_render",
                "--profile",
                "pacbio-core",
                "--include-element-long",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        ref_pacbio = (run_dir / "derived_sessions" / "ref_pacbio.xml").read_text(encoding="utf-8")
        self.assertIn("Draft Benchmark Regions 20250117", ref_pacbio)
        self.assertIn("HG002-T2TQ100-V1.1 Paternal", ref_pacbio)
        self.assertIn("HG002-T2TQ100-V1.1 Maternal", ref_pacbio)
        self.assertIn("Repeats", ref_pacbio)
        self.assertIn("Shadow SVs", ref_pacbio)
        self.assertIn("HG002 PacBio HiFi 48X", ref_pacbio)
        self.assertNotIn("HG002 Element Long Insert 34X", ref_pacbio)

        ref_element = (run_dir / "derived_sessions" / "ref_element_long.xml").read_text(encoding="utf-8")
        self.assertIn("Draft Benchmark Regions 20250117", ref_element)
        self.assertIn("HG002-T2TQ100-V1.1 Paternal", ref_element)
        self.assertIn("HG002-T2TQ100-V1.1 Maternal", ref_element)
        self.assertIn("Repeats", ref_element)
        self.assertIn("Shadow SVs", ref_element)
        self.assertIn("HG002 Element Long Insert 34X", ref_element)
        self.assertNotIn("HG002 PacBio HiFi 48X", ref_element)

        updated_run_doc = read_json(run_dir / "run.json")
        render_summary = updated_run_doc["state"]["render"]["summary"]
        self.assertEqual(render_summary["manifest_blueprints"]["pacbio"], "stvar_pacbio_grch38")
        self.assertEqual(render_summary["manifest_blueprints"]["element_long"], "stvar_element_long_grch38")
        self.assertEqual(render_summary["artifact_blueprints"]["ref_pacbio"], "stvar_pacbio_grch38")
        self.assertEqual(render_summary["artifact_blueprints"]["mat_pacbio"], "stvar_pacbio_grch38")
        self.assertEqual(render_summary["artifact_blueprints"]["pat_element_long"], "stvar_element_long_grch38")

    def test_curate_dry_run_and_export(self) -> None:
        run_dir = self._import_run("dryrun", "sample_session_with_element.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "dryrun",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "dryrun",
                "--model",
                "gpt-4.1",
                "--dry-run",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        for case in cases:
            self.assertEqual(case["curation"]["status"], "complete")
            result = case["curation"]["result"]
            self.assertIn(result["decision"], {"benchmark_correct", "comparison_correct", "unsure"})
            self.assertTrue(result["rationale_text"].strip())

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "export",
                "--run-id",
                "dryrun",
                "--outdir",
                str(self.out_dir),
                "--formats",
                "tsv,jsonl",
            ]
        )
        self.assertEqual(code, 0)

        tsv_path = self.out_dir / "dryrun_curation.tsv"
        jsonl_path = self.out_dir / "dryrun_curation.jsonl"
        self.assertTrue(tsv_path.exists())
        self.assertTrue(jsonl_path.exists())

        rows = [line for line in jsonl_path.read_text(encoding="utf-8").splitlines() if line.strip()]
        self.assertEqual(len(rows), len(cases))

    def test_curate_openai_backend_uses_responses_api(self) -> None:
        run_dir = self._import_run("openai_responses", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "openai_responses",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        response_payload = json.dumps(
            {
                "decision": "benchmark_correct",
                "ref_panel_assessment": "Mock Responses ref-panel assessment describing the reference-space evidence.",
                "mat_panel_assessment": "Mock Responses maternal-panel assessment describing the assembly-space evidence.",
                "pat_panel_assessment": "Mock Responses paternal-panel assessment describing the assembly-space evidence.",
                "rationale_text": "Mock Responses rationale that explicitly compares ref mat and pat evidence for the case.",
                "evidence_summary": "Mock summary naming the decisive ref and haplotype panels.",
                "confidence_note": "medium",
            }
        )
        responses_api = FakeResponsesApi(
            create_response=FakeOpenAIResponse(
                response_id="resp_sync_001",
                status="completed",
                output_text=response_payload,
            )
        )
        fake_client = FakeOpenAIClient(responses_api)

        prior_api_key = os.environ.get("OPENAI_API_KEY")
        os.environ["OPENAI_API_KEY"] = "test-key"
        try:
            with mock.patch("sv_curation_cli.cli.build_openai_client", return_value=fake_client):
                code = main(
                    [
                        "--runs-dir",
                        str(self.runs_dir),
                        "curate",
                        "--run-id",
                        "openai_responses",
                        "--model",
                        "gpt-4.1",
                        "--backend",
                        "openai",
                        "--max-cases",
                        "1",
                    ]
                )
        finally:
            if prior_api_key is None:
                os.environ.pop("OPENAI_API_KEY", None)
            else:
                os.environ["OPENAI_API_KEY"] = prior_api_key
        self.assertEqual(code, 0)

        self.assertEqual(len(responses_api.create_calls), 1)
        create_call = responses_api.create_calls[0]
        self.assertEqual(create_call["model"], "gpt-4.1")
        self.assertEqual(create_call["text"]["format"]["type"], "json_schema")
        self.assertEqual(create_call["text"]["format"]["name"], "sv_curation_result")
        self.assertNotIn("background", create_call)

        request_messages = create_call["input"]
        self.assertEqual(request_messages[0]["role"], "system")
        self.assertEqual(request_messages[1]["role"], "user")
        user_content = request_messages[1]["content"]
        self.assertEqual(sum(1 for item in user_content if item["type"] == "input_image"), 3)
        self.assertTrue(any(item["type"] == "input_text" and "artifact_key=ref_pacbio" in item["text"] for item in user_content))
        self.assertTrue(any(item["type"] == "input_text" and "artifact_key=mat_pacbio" in item["text"] for item in user_content))
        self.assertTrue(any(item["type"] == "input_text" and "artifact_key=pat_pacbio" in item["text"] for item in user_content))

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(cases[0]["curation"]["status"], "complete")
        self.assertEqual(cases[0]["curation"]["result"]["backend"], "openai")
        self.assertEqual(cases[0]["curation"]["result"]["response_id"], "resp_sync_001")
        self.assertIn("ref-panel assessment", cases[0]["curation"]["result"]["ref_panel_assessment"])
        self.assertEqual(cases[1]["curation"]["status"], "pending")

    def test_curate_openai_background_resume_uses_stored_response_id(self) -> None:
        run_dir = self._import_run("openai_background_resume", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "openai_background_resume",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        cases[0]["curation"]["status"] = "running"
        cases[0]["curation"]["updated_at"] = "2026-03-19T00:00:00Z"
        cases[0]["curation"]["error"] = None
        cases[0]["curation"]["result"] = None
        cases[0]["curation"]["response_id"] = "resp_resume_001"
        cases[0]["curation"]["response_status"] = "queued"
        cases[0]["curation"]["response_backend"] = "openai"
        write_jsonl(run_dir / "state" / "cases.jsonl", cases)

        response_payload = json.dumps(
            {
                "decision": "comparison_correct",
                "ref_panel_assessment": "Resumed background ref-panel assessment describing the reference-space evidence.",
                "mat_panel_assessment": "Resumed background maternal-panel assessment describing the decisive assembly evidence.",
                "pat_panel_assessment": "Resumed background paternal-panel assessment describing the non-decisive assembly evidence.",
                "rationale_text": "Resumed background rationale that compares ref mat and pat evidence before deciding.",
                "evidence_summary": "Resumed response summary naming the decisive maternal panel.",
                "confidence_note": "low",
            }
        )
        responses_api = FakeResponsesApi(
            retrieve_responses={
                "resp_resume_001": [
                    FakeOpenAIResponse(
                        response_id="resp_resume_001",
                        status="completed",
                        output_text=response_payload,
                    )
                ]
            }
        )
        fake_client = FakeOpenAIClient(responses_api)

        prior_api_key = os.environ.get("OPENAI_API_KEY")
        os.environ["OPENAI_API_KEY"] = "test-key"
        try:
            with mock.patch("sv_curation_cli.cli.build_openai_client", return_value=fake_client):
                code = main(
                    [
                        "--runs-dir",
                        str(self.runs_dir),
                        "curate",
                        "--run-id",
                        "openai_background_resume",
                        "--model",
                        "gpt-4.1",
                        "--backend",
                        "openai",
                        "--background",
                        "--poll-interval-sec",
                        "0",
                        "--max-cases",
                        "1",
                    ]
                )
        finally:
            if prior_api_key is None:
                os.environ.pop("OPENAI_API_KEY", None)
            else:
                os.environ["OPENAI_API_KEY"] = prior_api_key
        self.assertEqual(code, 0)

        self.assertEqual(responses_api.create_calls, [])
        self.assertEqual(responses_api.retrieve_calls, ["resp_resume_001"])

        updated_cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(updated_cases[0]["curation"]["status"], "complete")
        self.assertEqual(updated_cases[0]["curation"]["result"]["decision"], "comparison_correct")
        self.assertEqual(updated_cases[0]["curation"]["result"]["response_id"], "resp_resume_001")
        self.assertIn("maternal-panel assessment", updated_cases[0]["curation"]["result"]["mat_panel_assessment"])
        self.assertEqual(updated_cases[1]["curation"]["status"], "pending")

    def test_curate_codex_cli_backend_without_api_key(self) -> None:
        run_dir = self._import_run("codex_cli", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "codex_cli",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        log_path = self.tmpdir / "fake_codex_log.json"
        prior_api_key = os.environ.pop("OPENAI_API_KEY", None)
        os.environ["FAKE_CODEX_LOG"] = str(log_path)
        try:
            code = main(
                [
                    "--runs-dir",
                    str(self.runs_dir),
                    "curate",
                    "--run-id",
                    "codex_cli",
                    "--model",
                    "gpt-5-codex",
                    "--backend",
                    "codex-cli",
                    "--codex-cmd",
                    str(self.fake_codex),
                ]
            )
        finally:
            os.environ.pop("FAKE_CODEX_LOG", None)
            if prior_api_key is not None:
                os.environ["OPENAI_API_KEY"] = prior_api_key
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        for case in cases:
            self.assertEqual(case["curation"]["status"], "complete")
            result = case["curation"]["result"]
            self.assertEqual(result["backend"], "codex-cli")
            self.assertEqual(result["model"], "gpt-5-codex")
            self.assertEqual(result["prompt_version"], "v4-assembly-aware-haplotype-guidance-codex-cli")
            self.assertTrue(result["ref_panel_assessment"].strip())
            self.assertTrue(result["mat_panel_assessment"].strip())
            self.assertTrue(result["pat_panel_assessment"].strip())

        logged = json.loads(log_path.read_text(encoding="utf-8"))
        self.assertEqual(len(logged["images"]), 3)
        self.assertIn("artifact_key=ref_pacbio", logged["prompt"])
        self.assertIn("artifact_key=mat_pacbio", logged["prompt"])
        self.assertIn("artifact_key=pat_pacbio", logged["prompt"])
        self.assertIn("-c", logged["argv"])
        cfg_index = logged["argv"].index("-c")
        self.assertEqual(logged["argv"][cfg_index + 1], 'model_reasoning_effort="high"')

    def test_curate_max_cases_stops_after_one_dry_run_case(self) -> None:
        run_dir = self._import_run("curate_max_cases", "sample_session_with_element.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "curate_max_cases",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "curate_max_cases",
                "--model",
                "gpt-4.1",
                "--dry-run",
                "--max-cases",
                "1",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(sum(1 for case in cases if case["curation"]["status"] == "complete"), 1)
        self.assertEqual(sum(1 for case in cases if case["curation"]["status"] == "pending"), 1)

        curate_state = read_json(run_dir / "run.json")["state"]["curate"]
        self.assertEqual(curate_state["status"], "partial")
        self.assertEqual(curate_state["summary"]["max_cases"], 1)
        self.assertEqual(curate_state["summary"]["attempted_this_run"], 1)
        self.assertEqual(curate_state["summary"]["skipped_complete"], 0)
        self.assertEqual(curate_state["summary"]["remaining_eligible"], 1)
        self.assertEqual(curate_state["summary"]["stopped_reason"], "max_cases")

    def test_curate_resume_after_capped_run_skips_completed_cases(self) -> None:
        run_dir = self._import_run("curate_resume", "sample_session_with_element.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "curate_resume",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "curate_resume",
                "--model",
                "gpt-4.1",
                "--dry-run",
                "--max-cases",
                "1",
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "curate_resume",
                "--model",
                "gpt-4.1",
                "--dry-run",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertTrue(all(case["curation"]["status"] == "complete" for case in cases))

        curate_state = read_json(run_dir / "run.json")["state"]["curate"]
        self.assertEqual(curate_state["status"], "complete")
        self.assertEqual(curate_state["summary"]["attempted_this_run"], 1)
        self.assertEqual(curate_state["summary"]["skipped_complete"], 1)
        self.assertEqual(curate_state["summary"]["remaining_eligible"], 0)
        self.assertNotIn("stopped_reason", curate_state["summary"])

    def test_curate_missing_haplotype_locus_is_still_eligible(self) -> None:
        missing_pat_tsv = self.tmpdir / "curate_missing_pat.tsv"
        missing_pat_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "benchmark\tnonTR\tDEL\tchr1\t1000\t1200\t-200\tDEL\tSVTYPE=DEL;SVLEN=-200\tchr1\t999\t1200\tchr1\t2000\t2200\tNA\tNA\tNA\n"
                "comparison\tnonTR\tINS\tchr2\t5000\t5200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr2\t4999\t5200\tchr2\t7000\t7200\tchr2\t8000\t8200\n"
            ),
            encoding="utf-8",
        )
        run_dir = self._import_run_with_tsv("curate_skip_missing", "sample_session_with_element.xml", missing_pat_tsv)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "curate_skip_missing",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        rendered_cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(rendered_cases[0]["evidence"]["render"]["status"], "complete")
        self.assertTrue(Path(rendered_cases[0]["evidence"]["artifacts"]["ref_pacbio"]).exists())
        self.assertTrue(Path(rendered_cases[0]["evidence"]["artifacts"]["mat_pacbio"]).exists())
        self.assertNotIn("pat_pacbio", rendered_cases[0]["evidence"]["artifacts"])

        render_audit = build_audit(rendered_cases)
        self.assertEqual(render_audit["summary"]["missing_required_artifacts"], 0)
        self.assertEqual(render_audit["summary"]["cases_with_unavailable_haplotype_panels"], 1)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "curate_skip_missing",
                "--model",
                "gpt-4.1",
                "--dry-run",
                "--max-cases",
                "1",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(cases[0]["curation"]["status"], "complete")
        self.assertEqual(cases[1]["curation"]["status"], "pending")
        self.assertEqual(cases[0]["curation"]["result"]["unavailable_haplotype_panels"][0]["view"], "pat")
        self.assertIn("unavailable", cases[0]["curation"]["result"]["pat_panel_assessment"].lower())

        curate_state = read_json(run_dir / "run.json")["state"]["curate"]
        self.assertEqual(curate_state["status"], "partial")
        self.assertEqual(curate_state["summary"]["attempted_this_run"], 1)
        self.assertEqual(curate_state["summary"]["remaining_eligible"], 1)
        self.assertEqual(curate_state["summary"]["stopped_reason"], "max_cases")

    def test_curate_retries_failed_cases_by_default(self) -> None:
        run_dir = self._import_run("curate_retry_failed", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "curate_retry_failed",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        fail_once_file = self.tmpdir / "fake_codex_fail_once.marker"
        prior_api_key = os.environ.pop("OPENAI_API_KEY", None)
        os.environ["FAKE_CODEX_FAIL_ONCE_FILE"] = str(fail_once_file)
        try:
            code = main(
                [
                    "--runs-dir",
                    str(self.runs_dir),
                    "curate",
                    "--run-id",
                    "curate_retry_failed",
                    "--model",
                    "gpt-5-codex",
                    "--backend",
                    "codex-cli",
                    "--codex-cmd",
                    str(self.fake_codex),
                ]
            )
            self.assertEqual(code, 0)

            cases = read_jsonl(run_dir / "state" / "cases.jsonl")
            self.assertEqual(cases[0]["curation"]["status"], "failed")
            self.assertEqual(cases[1]["curation"]["status"], "complete")

            first_state = read_json(run_dir / "run.json")["state"]["curate"]
            self.assertEqual(first_state["status"], "partial")
            self.assertEqual(first_state["summary"]["attempted_this_run"], 2)
            self.assertEqual(first_state["summary"]["failed"], 1)

            code = main(
                [
                    "--runs-dir",
                    str(self.runs_dir),
                    "curate",
                    "--run-id",
                    "curate_retry_failed",
                    "--model",
                    "gpt-5-codex",
                    "--backend",
                    "codex-cli",
                    "--codex-cmd",
                    str(self.fake_codex),
                ]
            )
        finally:
            os.environ.pop("FAKE_CODEX_FAIL_ONCE_FILE", None)
            if prior_api_key is not None:
                os.environ["OPENAI_API_KEY"] = prior_api_key
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertTrue(all(case["curation"]["status"] == "complete" for case in cases))

        curate_state = read_json(run_dir / "run.json")["state"]["curate"]
        self.assertEqual(curate_state["status"], "complete")
        self.assertEqual(curate_state["summary"]["attempted_this_run"], 1)
        self.assertEqual(curate_state["summary"]["skipped_complete"], 1)
        self.assertEqual(curate_state["summary"]["failed"], 0)
        self.assertEqual(curate_state["summary"]["remaining_eligible"], 0)

    def test_curate_persists_mid_run_checkpoint_and_interrupt_state(self) -> None:
        run_dir = self._import_run("curate_interrupt", "sample_session_pacbio_only.xml")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "curate_interrupt",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        env = os.environ.copy()
        env.pop("OPENAI_API_KEY", None)
        env["FAKE_CODEX_SLEEP_SEC"] = "1.5"
        proc = subprocess.Popen(
            [
                sys.executable,
                str(ROOT / "curate_sv.py"),
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "curate_interrupt",
                "--model",
                "gpt-5-codex",
                "--backend",
                "codex-cli",
                "--codex-cmd",
                str(self.fake_codex),
            ],
            cwd=str(ROOT),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        run_json_path = run_dir / "run.json"
        cases_path = run_dir / "state" / "cases.jsonl"
        saw_mid_run_checkpoint = False
        deadline = time.time() + 15
        while time.time() < deadline:
            if proc.poll() is not None:
                break
            run_doc = read_json(run_json_path)
            curate_state = run_doc.get("state", {}).get("curate", {})
            cases = read_jsonl(cases_path)
            if (
                curate_state.get("status") == "running"
                and any(case["curation"]["status"] == "complete" for case in cases)
                and curate_state.get("summary", {}).get("attempted_this_run", 0) >= 1
            ):
                saw_mid_run_checkpoint = True
                break
            time.sleep(0.1)

        try:
            self.assertTrue(saw_mid_run_checkpoint)
            proc.send_signal(signal.SIGINT)
            stdout, stderr = proc.communicate(timeout=15)
        except subprocess.TimeoutExpired:
            proc.kill()
            stdout, stderr = proc.communicate()
            self.fail(f"curate subprocess did not exit after SIGINT: stdout={stdout} stderr={stderr}")

        self.assertNotEqual(proc.returncode, 0)

        curate_state = read_json(run_json_path)["state"]["curate"]
        self.assertEqual(curate_state["status"], "partial")
        self.assertEqual(curate_state["summary"]["stopped_reason"], "interrupted")
        self.assertGreaterEqual(curate_state["summary"]["attempted_this_run"], 1)

        cases = read_jsonl(cases_path)
        self.assertEqual(sum(1 for case in cases if case["curation"]["status"] == "complete"), 1)
        self.assertEqual(sum(1 for case in cases if case["curation"]["status"] == "pending"), 1)

    def test_render_resume_skips_existing_without_force(self) -> None:
        run_dir = self._import_run("resume", "sample_session_with_element.xml")

        args = [
            "--runs-dir",
            str(self.runs_dir),
            "render",
            "--run-id",
            "resume",
            "--profile",
            "pacbio-core",
            "--workers",
            "2",
            "--igv-cmd",
            str(self.fake_igv),
        ]
        code = main(args)
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        first_path = Path(cases[0]["evidence"]["artifacts"]["ref_pacbio"])
        self.assertTrue(first_path.exists())
        first_mtime = first_path.stat().st_mtime

        time.sleep(1.1)
        code = main(args)
        self.assertEqual(code, 0)
        second_mtime = first_path.stat().st_mtime
        self.assertEqual(first_mtime, second_mtime)

    def test_curate_batch_creates_request_jsonl(self) -> None:
        run_dir = self._import_run("batch_prepare", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_prepare",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "batch_prepare",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        run_doc = read_json(run_dir / "run.json")
        state = run_doc["state"]["curate_batch"]
        self.assertEqual(state["status"], "prepared")
        request_file = Path(state["request_file"])
        self.assertTrue(request_file.exists())
        lines = [ln for ln in request_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
        self.assertGreaterEqual(len(lines), 1)
        first = json.loads(lines[0])
        self.assertIn("custom_id", first)
        self.assertEqual(first["url"], "/v1/chat/completions")
        msgs = first["body"]["messages"]
        self.assertEqual(msgs[0]["role"], "system")
        self.assertEqual(msgs[1]["role"], "user")
        content = msgs[1]["content"]
        self.assertEqual(content[0]["type"], "text")
        payload = json.loads(content[0]["text"])
        self.assertEqual(payload["evidence_panels"][0]["artifact_key"], "ref_pacbio")
        self.assertEqual(payload["case_summary"]["sv_type"], "INS")
        self.assertEqual(payload["case_summary"]["track_mode"], "full")
        self.assertTrue(any("haplotype-resolved evidence" in item for item in payload["analysis_checklist"]))
        self.assertIn("assembly_haplotype_panels", payload["panel_interpretation_guide"])
        self.assertIn("ref_panel_assessment", payload["expected_output_fields"])
        self.assertEqual(content[1]["type"], "text")
        self.assertIn("artifact_key=ref_pacbio", content[1]["text"])
        self.assertIn("view=ref", content[1]["text"])
        self.assertIn("technology=PacBio HiFi", content[1]["text"])
        self.assertIn("panel_semantics=reference_space", content[1]["text"])
        self.assertEqual(content[2]["type"], "image_url")
        self.assertEqual(state["prompt_version"], "v4-assembly-aware-haplotype-guidance-batch")

    def test_curate_batch_includes_manifest_blueprint_labels(self) -> None:
        manifest_path = ROOT / "docs" / "hg002_q100_sources.draft.yaml"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "batch_manifest_labels",
                "--sampled-tsv",
                str(FIXTURES / "sample_sv.tsv"),
                "--ref-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--mat-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--pat-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--session-manifest",
                str(manifest_path),
            ]
        )
        self.assertEqual(code, 0)

        run_dir = self.runs_dir / "batch_manifest_labels"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_manifest_labels",
                "--profile",
                "pacbio-core",
                "--include-element-long",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "batch_manifest_labels",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        run_doc = read_json(run_dir / "run.json")
        request_file = Path(run_doc["state"]["curate_batch"]["request_file"])
        first = json.loads(request_file.read_text(encoding="utf-8").splitlines()[0])
        content = first["body"]["messages"][1]["content"]
        label_texts = [item["text"] for item in content if item["type"] == "text"][1:]
        self.assertTrue(any("blueprint=stvar_pacbio_grch38" in text for text in label_texts))
        self.assertTrue(any("blueprint=stvar_element_long_grch38" in text for text in label_texts))

    def test_curate_batch_limits_blueprint_labels_to_manifest_filtered_artifacts(self) -> None:
        manifest_path = ROOT / "docs" / "hg002_q100_sources.draft.yaml"
        assembly_tsv = self.tmpdir / "assembly_manifest.tsv"
        assembly_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "comparison\tnonTR\tINS\tchr1\t1000\t1200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr1\t999\t1200\t"
                "chr1_MATERNAL\t2000\t2200\tchr1_PATERNAL\t3000\t3200\n"
            ),
            encoding="utf-8",
        )
        shared_assembly_session = self.tmpdir / "shared_assembly_manifest.xml"
        write_session_with_genome(
            FIXTURES / "sample_session_manifest.xml",
            shared_assembly_session,
            "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "import",
                "--run-id",
                "batch_manifest_mixed",
                "--sampled-tsv",
                str(assembly_tsv),
                "--ref-session",
                str(FIXTURES / "sample_session_manifest.xml"),
                "--mat-session",
                str(shared_assembly_session),
                "--pat-session",
                str(shared_assembly_session),
                "--session-manifest",
                str(manifest_path),
            ]
        )
        self.assertEqual(code, 0)

        run_dir = self.runs_dir / "batch_manifest_mixed"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_manifest_mixed",
                "--profile",
                "pacbio-core",
                "--include-element-long",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        render_summary = read_json(run_dir / "run.json")["state"]["render"]["summary"]
        self.assertEqual(render_summary["artifact_blueprints"]["ref_pacbio"], "stvar_pacbio_grch38")
        self.assertNotIn("mat_pacbio", render_summary["artifact_blueprints"])
        self.assertNotIn("pat_pacbio", render_summary["artifact_blueprints"])

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "batch_manifest_mixed",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        run_doc = read_json(run_dir / "run.json")
        request_file = Path(run_doc["state"]["curate_batch"]["request_file"])
        first = json.loads(request_file.read_text(encoding="utf-8").splitlines()[0])
        content = first["body"]["messages"][1]["content"]
        payload = json.loads(content[0]["text"])
        evidence_panels = {item["artifact_key"]: item for item in payload["evidence_panels"]}
        self.assertEqual(evidence_panels["ref_pacbio"]["blueprint_id"], "stvar_pacbio_grch38")
        self.assertIsNone(evidence_panels["mat_pacbio"]["blueprint_id"])
        self.assertIsNone(evidence_panels["pat_pacbio"]["blueprint_id"])

        label_texts = [item["text"] for item in content if item["type"] == "text"][1:]
        ref_label = next(text for text in label_texts if "artifact_key=ref_pacbio" in text)
        mat_label = next(text for text in label_texts if "artifact_key=mat_pacbio" in text)
        pat_label = next(text for text in label_texts if "artifact_key=pat_pacbio" in text)
        self.assertIn("blueprint=stvar_pacbio_grch38", ref_label)
        self.assertNotIn("blueprint=", mat_label)
        self.assertNotIn("blueprint=", pat_label)

    def test_curate_batch_includes_cases_with_missing_haplotype_locus(self) -> None:
        missing_pat_tsv = self.tmpdir / "missing_pat.tsv"
        missing_pat_tsv.write_text(
            (
                "unique_to\tTR_anno\tsv_cat\tCHROM\tPOS\tEND\tSVLEN\tSVTYPE\tINFO\tGRCh38_chr\tGRCh38_start\tGRCh38_end\t"
                "mat_chr\tmat_start\tmat_end\tpat_chr\tpat_start\tpat_end\n"
                "benchmark\tnonTR\tDEL\tchr1\t1000\t1200\t-200\tDEL\tSVTYPE=DEL;SVLEN=-200\tchr1\t999\t1200\tchr1\t2000\t2200\tNA\tNA\tNA\n"
                "comparison\tnonTR\tINS\tchr2\t5000\t5200\t200\tINS\tSVTYPE=INS;SVLEN=200\tchr2\t4999\t5200\tchr2\t7000\t7200\tchr2\t8000\t8200\n"
            ),
            encoding="utf-8",
        )
        run_dir = self._import_run_with_tsv("batch_skip_missing", "sample_session_with_element.xml", missing_pat_tsv)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_skip_missing",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "batch_skip_missing",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        run_doc = read_json(run_dir / "run.json")
        self.assertEqual(run_doc["state"]["curate_batch"]["status"], "prepared")
        self.assertEqual(run_doc["state"]["curate_batch"]["request_count"], 2)
        self.assertEqual(run_doc["state"]["curate_batch"]["skipped_missing_artifacts"], 0)

        request_file = Path(run_doc["state"]["curate_batch"]["request_file"])
        rows = [json.loads(line) for line in request_file.read_text(encoding="utf-8").splitlines() if line.strip()]
        self.assertEqual(len(rows), 2)
        first_payload = json.loads(rows[0]["body"]["messages"][1]["content"][0]["text"])
        self.assertEqual([item["artifact_key"] for item in first_payload["evidence_panels"]], ["ref_pacbio", "mat_pacbio"])
        self.assertEqual(first_payload["unavailable_haplotype_panels"][0]["view"], "pat")
        self.assertIn("assembly haplotype itself", first_payload["panel_interpretation_guide"]["assembly_haplotype_panels"])

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(cases[0]["curation"]["status"], "pending")
        self.assertEqual(cases[1]["curation"]["status"], "pending")

        report = build_audit(cases)
        self.assertEqual(report["summary"]["curation_failed"], 0)
        self.assertEqual(report["summary"]["curation_skipped"], 0)
        self.assertEqual(report["summary"]["missing_required_artifacts"], 0)
        self.assertEqual(report["summary"]["cases_with_unavailable_haplotype_panels"], 1)

    def test_ingest_batch_results_updates_cases(self) -> None:
        run_dir = self._import_run("batch_ingest", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_ingest",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        results_path = self.tmpdir / "batch_results.jsonl"
        with results_path.open("w", encoding="utf-8") as handle:
            for case in cases:
                body = {
                    "id": "chatcmpl_fake",
                    "object": "chat.completion",
                    "model": "gpt-4.1",
                    "choices": [
                        {
                            "index": 0,
                            "message": {
                                "role": "assistant",
                                "content": json.dumps(
                                    {
                                        "decision": "benchmark_correct",
                                        "ref_panel_assessment": "Mock batch ref-panel assessment from synthetic result payload.",
                                        "mat_panel_assessment": "Mock batch maternal-panel assessment from synthetic result payload.",
                                        "pat_panel_assessment": "Mock batch paternal-panel assessment from synthetic result payload.",
                                        "rationale_text": "Mock batch rationale from synthetic result payload.",
                                        "evidence_summary": "Mock summary from synthetic batch output.",
                                        "confidence_note": "high",
                                    }
                                ),
                            },
                            "finish_reason": "stop",
                        }
                    ],
                }
                row = {
                    "custom_id": case["case_id"],
                    "response": {
                        "status_code": 200,
                        "body": body,
                    },
                    "error": None,
                }
                handle.write(json.dumps(row) + "\n")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "ingest-batch-results",
                "--run-id",
                "batch_ingest",
                "--results-jsonl",
                str(results_path),
                "--model-fallback",
                "gpt-4.1",
            ]
        )
        self.assertEqual(code, 0)

        updated = read_jsonl(run_dir / "state" / "cases.jsonl")
        for case in updated:
            self.assertEqual(case["curation"]["status"], "complete")
            self.assertEqual(case["curation"]["result"]["decision"], "benchmark_correct")
            self.assertEqual(case["curation"]["result"]["prompt_version"], "v1-batch")
            self.assertTrue(case["curation"]["result"]["ref_panel_assessment"].strip())

    def test_ingest_batch_results_preserves_batch_provenance_for_reporting(self) -> None:
        run_dir = self._import_run("batch_ingest_report", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "batch_ingest_report",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "batch_ingest_report",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        results_path = self.tmpdir / "batch_report_results.jsonl"
        with results_path.open("w", encoding="utf-8") as handle:
            for case in cases:
                body = {
                    "id": "chatcmpl_fake",
                    "object": "chat.completion",
                    "model": "gpt-4.1",
                    "choices": [
                        {
                            "index": 0,
                            "message": {
                                "role": "assistant",
                                "content": json.dumps(
                                    {
                                        "decision": "benchmark_correct",
                                        "ref_panel_assessment": "Mock batch ref-panel assessment from synthetic result payload.",
                                        "mat_panel_assessment": "Mock batch maternal-panel assessment from synthetic result payload.",
                                        "pat_panel_assessment": "Mock batch paternal-panel assessment from synthetic result payload.",
                                        "rationale_text": "Mock batch rationale from synthetic result payload.",
                                        "evidence_summary": "Mock summary from synthetic batch output.",
                                        "confidence_note": "high",
                                    }
                                ),
                            },
                            "finish_reason": "stop",
                        }
                    ],
                }
                row = {
                    "custom_id": case["case_id"],
                    "response": {
                        "status_code": 200,
                        "body": body,
                    },
                    "error": None,
                }
                handle.write(json.dumps(row) + "\n")

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "ingest-batch-results",
                "--run-id",
                "batch_ingest_report",
                "--results-jsonl",
                str(results_path),
                "--model-fallback",
                "gpt-4.1",
            ]
        )
        self.assertEqual(code, 0)

        labels_path = self.tmpdir / "batch_report_labels.jsonl"
        labels_path.write_text(
            "\n".join(
                json.dumps(
                    {
                        "case_id": case["case_id"],
                        "expected_decision": "benchmark_correct",
                    }
                )
                for case in cases
            )
            + "\n",
            encoding="utf-8",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "evaluate",
                "--run-id",
                "batch_ingest_report",
                "--labels",
                str(labels_path),
            ]
        )
        self.assertEqual(code, 0)

        report_path = self.tmpdir / "batch_report.json"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "report",
                "--run-id",
                "batch_ingest_report",
                "--out",
                str(report_path),
            ]
        )
        self.assertEqual(code, 0)

        run_doc = read_json(run_dir / "run.json")
        curate_state = run_doc["state"]["curate"]
        self.assertEqual(curate_state["backend"], "openai-batch")
        self.assertEqual(curate_state["model"], "gpt-4.1")
        self.assertEqual(curate_state["prompt_version"], "v4-assembly-aware-haplotype-guidance-batch")

        evaluate_state = run_doc["state"]["evaluate"]
        self.assertEqual(evaluate_state["backend"], "openai-batch")
        self.assertEqual(evaluate_state["model"], "gpt-4.1")
        self.assertEqual(evaluate_state["prompt_version"], "v4-assembly-aware-haplotype-guidance-batch")

        report = read_json(report_path)
        self.assertEqual(report["curate"]["backend"], "openai-batch")
        self.assertEqual(report["curate"]["model"], "gpt-4.1")
        self.assertEqual(report["curate"]["prompt_version"], "v4-assembly-aware-haplotype-guidance-batch")
        self.assertEqual(report["evaluate"]["prompt_version"], "v4-assembly-aware-haplotype-guidance-batch")

    def test_evaluate_scores_run_against_labels(self) -> None:
        run_dir = self._import_run("evaluate_run", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "evaluate_run",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "evaluate_run",
                "--model",
                "gpt-4.1",
                "--dry-run",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        labels_path = self.tmpdir / "labels.jsonl"
        label_rows = [
            {"case_id": cases[0]["case_id"], "expected_decision": cases[0]["curation"]["result"]["decision"]},
            {"case_id": cases[1]["case_id"], "expected_decision": "benchmark_correct"},
        ]
        labels_path.write_text("\n".join(json.dumps(row) for row in label_rows) + "\n", encoding="utf-8")

        report_path = self.tmpdir / "evaluation_report.json"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "evaluate",
                "--run-id",
                "evaluate_run",
                "--labels",
                str(labels_path),
                "--out",
                str(report_path),
            ]
        )
        self.assertEqual(code, 0)
        self.assertTrue(report_path.exists())

        run_doc = read_json(run_dir / "run.json")
        report = run_doc["state"]["evaluate"]
        self.assertEqual(report["status"], "complete")
        self.assertEqual(report["summary"]["labeled_cases"], 2)
        self.assertEqual(report["summary"]["scored_cases"], 2)
        self.assertEqual(report["summary"]["correct"], 1)
        self.assertEqual(report["summary"]["incorrect"], 1)
        self.assertEqual(report["prompt_version"], "v4-assembly-aware-haplotype-guidance")
        self.assertAlmostEqual(report["summary"]["agreement_rate"], 0.5)
        self.assertIn("INS", report["by_sv_type"])
        self.assertIn("DEL", report["by_sv_type"])
        self.assertEqual(report["by_region_class"]["other"]["total"], 1)
        self.assertEqual(report["by_region_class"]["tandem_repeat_or_difficult"]["total"], 1)

    def test_report_summarizes_run_state(self) -> None:
        run_dir = self._import_run("report_run", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "report_run",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate-batch",
                "--run-id",
                "report_run",
                "--model",
                "gpt-4.1",
                "--image-mode",
                "data-url",
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "report_run",
                "--model",
                "gpt-4.1",
                "--dry-run",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        labels_path = self.tmpdir / "report_labels.jsonl"
        labels_path.write_text(
            "\n".join(
                json.dumps(
                    {
                        "case_id": case["case_id"],
                        "expected_decision": case["curation"]["result"]["decision"],
                    }
                )
                for case in cases
            )
            + "\n",
            encoding="utf-8",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "evaluate",
                "--run-id",
                "report_run",
                "--labels",
                str(labels_path),
            ]
        )
        self.assertEqual(code, 0)

        report_path = self.tmpdir / "run_report.json"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "report",
                "--run-id",
                "report_run",
                "--out",
                str(report_path),
                "--max-problem-cases",
                "2",
            ]
        )
        self.assertEqual(code, 0)

        report = read_json(report_path)
        self.assertEqual(report["run_id"], "report_run")
        self.assertEqual(report["summary"]["render_complete"], 2)
        self.assertEqual(report["summary"]["curation_complete"], 2)
        self.assertEqual(report["summary"]["curation_pending"], 0)
        self.assertEqual(report["curate"]["prompt_version"], "v4-assembly-aware-haplotype-guidance")
        self.assertEqual(report["batch"]["status"], "prepared")
        self.assertEqual(report["batch"]["request_count"], 2)
        self.assertEqual(report["evaluate"]["summary"]["agreement_rate"], 1.0)
        self.assertEqual(report["problem_case_count"], 0)
        self.assertEqual(report["problem_cases"], [])

    def test_dashboard_generates_html_with_rationale_and_metadata(self) -> None:
        run_dir = self._import_run("dashboard_run", "sample_session_with_element.xml")
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "render",
                "--run-id",
                "dashboard_run",
                "--profile",
                "pacbio-core",
                "--workers",
                "2",
                "--igv-cmd",
                str(self.fake_igv),
            ]
        )
        self.assertEqual(code, 0)

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "curate",
                "--run-id",
                "dashboard_run",
                "--model",
                "gpt-4.1",
                "--dry-run",
            ]
        )
        self.assertEqual(code, 0)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        labels_path = self.tmpdir / "dashboard_labels.jsonl"
        labels_path.write_text(
            "\n".join(
                json.dumps(
                    {
                        "case_id": case["case_id"],
                        "expected_decision": case["curation"]["result"]["decision"],
                        "notes": f"label-note-{index}",
                    }
                )
                for index, case in enumerate(cases, start=1)
            )
            + "\n",
            encoding="utf-8",
        )

        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "evaluate",
                "--run-id",
                "dashboard_run",
                "--labels",
                str(labels_path),
            ]
        )
        self.assertEqual(code, 0)

        out_path = self.tmpdir / "dashboard.html"
        code = main(
            [
                "--runs-dir",
                str(self.runs_dir),
                "dashboard",
                "--run-id",
                "dashboard_run",
                "--out",
                str(out_path),
            ]
        )
        self.assertEqual(code, 0)
        self.assertTrue(out_path.exists())

        html = out_path.read_text(encoding="utf-8")
        self.assertIn("SV Curation Dashboard", html)
        self.assertIn(cases[0]["case_id"], html)
        self.assertIn("Dry-run heuristic decision based on unique_to label", html)
        self.assertIn("ref_panel_assessment", html)
        self.assertIn('"expected_decision"', html)
        self.assertIn('"SVTYPE"', html)
        self.assertIn("label-note-1", html)

        run_doc = read_json(run_dir / "run.json")
        dashboard_state = run_doc["state"]["dashboard"]
        self.assertEqual(dashboard_state["status"], "complete")
        self.assertEqual(Path(dashboard_state["file"]).resolve(), out_path.resolve())
        self.assertEqual(Path(dashboard_state["labels_path"]).resolve(), labels_path.resolve())

    def test_render_logs_progress_to_stderr_and_keeps_json_stdout(self) -> None:
        self._import_run("render_logging", "sample_session_pacbio_only.xml")

        stdout_buffer = io.StringIO()
        stderr_buffer = io.StringIO()
        with contextlib.redirect_stdout(stdout_buffer), contextlib.redirect_stderr(stderr_buffer):
            code = main(
                [
                    "--runs-dir",
                    str(self.runs_dir),
                    "render",
                    "--run-id",
                    "render_logging",
                    "--profile",
                    "pacbio-core",
                    "--workers",
                    "2",
                    "--igv-cmd",
                    str(self.fake_igv),
                ]
            )
        self.assertEqual(code, 0)

        stdout_payload = json.loads(stdout_buffer.getvalue())
        self.assertEqual(stdout_payload["status"], "complete")

        stderr_text = stderr_buffer.getvalue()
        self.assertIn("render: prepared", stderr_text)
        self.assertIn("render: completed", stderr_text)

    def test_quiet_suppresses_progress_logs(self) -> None:
        self._import_run("quiet_report", "sample_session_pacbio_only.xml")

        stdout_buffer = io.StringIO()
        stderr_buffer = io.StringIO()
        with contextlib.redirect_stdout(stdout_buffer), contextlib.redirect_stderr(stderr_buffer):
            code = main(
                [
                    "--runs-dir",
                    str(self.runs_dir),
                    "--quiet",
                    "report",
                    "--run-id",
                    "quiet_report",
                ]
            )
        self.assertEqual(code, 0)
        self.assertEqual(stderr_buffer.getvalue(), "")
        self.assertEqual(json.loads(stdout_buffer.getvalue())["run_id"], "quiet_report")


if __name__ == "__main__":
    unittest.main()
