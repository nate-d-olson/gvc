from __future__ import annotations

import json
import os
import tempfile
import time
import unittest
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sv_curation_cli.cli import build_audit, main, read_json, read_jsonl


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

result = {
    'decision': 'benchmark_correct',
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
            self.assertEqual(result["prompt_version"], "v2-labeled-evidence-codex-cli")

        logged = json.loads(log_path.read_text(encoding="utf-8"))
        self.assertEqual(len(logged["images"]), 3)
        self.assertIn("artifact_key=ref_pacbio", logged["prompt"])
        self.assertIn("artifact_key=mat_pacbio", logged["prompt"])
        self.assertIn("artifact_key=pat_pacbio", logged["prompt"])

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
        self.assertEqual(content[1]["type"], "text")
        self.assertIn("artifact_key=ref_pacbio", content[1]["text"])
        self.assertIn("view=ref", content[1]["text"])
        self.assertIn("technology=PacBio HiFi", content[1]["text"])
        self.assertEqual(content[2]["type"], "image_url")
        self.assertEqual(state["prompt_version"], "v2-labeled-evidence-batch")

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

    def test_curate_batch_skips_missing_required_artifacts(self) -> None:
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
        self.assertEqual(run_doc["state"]["curate_batch"]["request_count"], 1)
        self.assertEqual(run_doc["state"]["curate_batch"]["skipped_missing_artifacts"], 1)

        cases = read_jsonl(run_dir / "state" / "cases.jsonl")
        self.assertEqual(cases[0]["curation"]["status"], "skipped")
        self.assertIn("Skipped batch curation", cases[0]["curation"]["error"])
        self.assertEqual(cases[1]["curation"]["status"], "pending")

        report = build_audit(cases)
        self.assertEqual(report["summary"]["curation_failed"], 0)
        self.assertEqual(report["summary"]["curation_skipped"], 1)
        self.assertEqual(report["details"][0]["curation_status"], "skipped")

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


if __name__ == "__main__":
    unittest.main()
