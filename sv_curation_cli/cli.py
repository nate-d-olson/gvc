#!/usr/bin/env python3
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
from urllib.parse import urlparse
import uuid
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

import yaml

REQUIRED_COLUMNS = [
    "unique_to",
    "TR_anno",
    "sv_cat",
    "CHROM",
    "POS",
    "END",
    "SVLEN",
    "SVTYPE",
    "INFO",
    "GRCh38_chr",
    "GRCh38_start",
    "GRCh38_end",
    "mat_chr",
    "mat_start",
    "mat_end",
    "pat_chr",
    "pat_start",
    "pat_end",
]

DECISIONS = {"benchmark_correct", "comparison_correct", "unsure"}
PROFILE_PACBIO_CORE = "pacbio-core"
CURATION_STATUS_SKIPPED = "skipped"
MANIFEST_RESOURCE_SECTIONS = (
    "references",
    "benchmarks",
    "stratifications",
    "alignments",
    "comparison_callsets",
)
PROFILE_MANIFEST_BLUEPRINTS = {
    PROFILE_PACBIO_CORE: {
        "pacbio": "stvar_pacbio_grch38",
        "element_long": "stvar_element_long_grch38",
    }
}
ARTIFACT_SPECS = (
    {"artifact_key": "ref_pacbio", "view": "ref", "technology": "pacbio", "required": True},
    {"artifact_key": "mat_pacbio", "view": "mat", "technology": "pacbio", "required": True},
    {"artifact_key": "pat_pacbio", "view": "pat", "technology": "pacbio", "required": True},
    {"artifact_key": "ref_element_long", "view": "ref", "technology": "element_long", "required": False},
    {"artifact_key": "mat_element_long", "view": "mat", "technology": "element_long", "required": False},
    {"artifact_key": "pat_element_long", "view": "pat", "technology": "element_long", "required": False},
)
VIEW_LABELS = {"ref": "Reference", "mat": "Maternal", "pat": "Paternal"}
TECH_LABELS = {"pacbio": "PacBio HiFi", "element_long": "Element Long Insert"}

TECH_PATTERNS = {
    "pacbio": [
        "pacbio",
        "hifi",
        "revio",
    ],
    "element_long": [
        "element-lnginsert",
        "element_lnginsert",
        "element lnginsert",
        "element long insert",
        "lnginsert",
    ],
}

LOCK = threading.Lock()


class CurationError(RuntimeError):
    pass


def iso_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def batch_timestamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(row, ensure_ascii=False) + "\n")


def append_jsonl(path: Path, row: dict[str, Any]) -> None:
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(row, ensure_ascii=False) + "\n")


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if not path.exists():
        return rows
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            rows.append(json.loads(line))
    return rows


def normalize_int(value: str | None, default: int | None = None) -> int | None:
    if value is None:
        return default
    text = str(value).strip()
    if not text or text in {".", "NA", "nan", "NaN"}:
        return default
    try:
        return int(float(text))
    except ValueError:
        return default


def to_locus(chrom: str, start0: str | int | None, end1: str | int | None) -> str | None:
    if chrom is None:
        return None
    chrom = str(chrom).strip()
    if not chrom:
        return None
    s = normalize_int(str(start0) if start0 is not None else None)
    e = normalize_int(str(end1) if end1 is not None else None)
    if s is None or e is None:
        return None
    s1 = max(1, s + 1)
    if e < s1:
        e = s1
    return f"{chrom}:{s1}-{e}"


def slug_hash(text: str, length: int = 8) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:length]


def detect_tech(text: str, tech: str) -> bool:
    lowered = text.lower()
    for pattern in TECH_PATTERNS[tech]:
        if pattern in lowered:
            return True
    return False


def normalize_resource_uri(uri: str) -> str:
    text = str(uri).strip()
    if not text:
        return text

    if text.startswith("s3://"):
        remainder = text[len("s3://") :]
        bucket, _, key = remainder.partition("/")
        if bucket and key:
            return f"https://{bucket}.s3.amazonaws.com/{key}"
        return text

    if text.startswith("gs://"):
        remainder = text[len("gs://") :]
        bucket, _, key = remainder.partition("/")
        if bucket and key:
            return f"https://storage.googleapis.com/{bucket}/{key}"
        return text

    return text


def is_streamable_or_existing_path(uri: str) -> bool:
    normalized = normalize_resource_uri(uri)
    parsed = urlparse(normalized)
    if parsed.scheme in {"http", "https", "ftp", "ftps", "file"}:
        return True

    path = Path(uri).expanduser()
    return path.exists()


def infer_index_uri(data_uri: str, resource_type: str) -> str | None:
    normalized = normalize_resource_uri(data_uri)
    rtype = resource_type.lower()
    if rtype == "bam":
        if normalized.endswith(".bam"):
            return normalized + ".bai"
        return normalized + ".bai"
    if rtype == "cram":
        if normalized.endswith(".cram"):
            return normalized + ".crai"
        return normalized + ".crai"
    return None


def load_session_manifest(path: Path) -> dict[str, Any]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            manifest = yaml.safe_load(handle)
    except FileNotFoundError as exc:
        raise CurationError(f"Session manifest not found: {path}") from exc
    except yaml.YAMLError as exc:
        raise CurationError(f"Failed to parse session manifest {path}: {exc}") from exc

    if not isinstance(manifest, dict):
        raise CurationError(f"Session manifest must be a mapping: {path}")
    if not isinstance(manifest.get("session_blueprints"), dict):
        raise CurationError(f"Session manifest is missing session_blueprints: {path}")
    return manifest


def manifest_resource_index(manifest: dict[str, Any]) -> dict[str, str]:
    index: dict[str, str] = {}
    for section in MANIFEST_RESOURCE_SECTIONS:
        section_payload = manifest.get(section, {})
        if not isinstance(section_payload, dict):
            continue
        for resource_id, resource_payload in section_payload.items():
            if not isinstance(resource_payload, dict):
                continue
            uri = str(resource_payload.get("uri", "")).strip()
            if uri:
                index[str(resource_id)] = normalize_resource_uri(uri)
    return index


def resolve_manifest_keep_uris(manifest: dict[str, Any], blueprint_id: str) -> set[str]:
    blueprints = manifest.get("session_blueprints", {})
    if blueprint_id not in blueprints:
        raise CurationError(f"Session manifest is missing blueprint: {blueprint_id}")

    blueprint = blueprints[blueprint_id]
    keep_ids = blueprint.get("keep", [])
    if not isinstance(keep_ids, list):
        raise CurationError(f"Manifest blueprint {blueprint_id} has invalid keep list")

    resources = manifest_resource_index(manifest)
    keep_uris: set[str] = set()
    missing_ids: list[str] = []
    for resource_id in keep_ids:
        resource_uri = resources.get(str(resource_id))
        if not resource_uri:
            missing_ids.append(str(resource_id))
            continue
        keep_uris.add(resource_uri)

    if missing_ids:
        raise CurationError(
            f"Manifest blueprint {blueprint_id} references unknown resources: {', '.join(sorted(missing_ids))}"
        )

    return keep_uris


def manifest_blueprints_for_render(profile: str, techs: list[str], manifest: dict[str, Any]) -> dict[str, str]:
    profile_blueprints = PROFILE_MANIFEST_BLUEPRINTS.get(profile)
    if not profile_blueprints:
        raise CurationError(f"No manifest blueprint mapping is configured for profile: {profile}")

    selected: dict[str, str] = {}
    known_blueprints = manifest.get("session_blueprints", {})
    for tech in techs:
        blueprint_id = profile_blueprints.get(tech)
        if not blueprint_id:
            raise CurationError(f"No manifest blueprint is configured for profile={profile} tech={tech}")
        if blueprint_id not in known_blueprints:
            raise CurationError(f"Session manifest is missing blueprint: {blueprint_id}")
        selected[tech] = blueprint_id
    return selected


def artifact_key_for(view: str, tech: str) -> str:
    return f"{view}_{tech}"


def set_case_curation_state(case: dict[str, Any], status: str, *, error: str | None, result: dict[str, Any] | None) -> None:
    case["curation"]["status"] = status
    case["curation"]["updated_at"] = iso_now()
    case["curation"]["error"] = error
    case["curation"]["result"] = result


def curation_status_counts(cases: list[dict[str, Any]]) -> dict[str, int]:
    return {
        "complete": sum(1 for case in cases if case["curation"].get("status") == "complete"),
        "failed": sum(1 for case in cases if case["curation"].get("status") == "failed"),
        "skipped": sum(1 for case in cases if case["curation"].get("status") == CURATION_STATUS_SKIPPED),
    }


def count_curate_remaining_eligible_cases(
    cases: list[dict[str, Any]],
    *,
    force: bool,
    blueprint_by_artifact: dict[str, str] | None = None,
    blueprint_by_tech: dict[str, str] | None = None,
) -> int:
    remaining = 0
    for case in cases:
        if case["curation"]["status"] == "complete" and not force:
            continue
        _, _, missing = collect_case_evidence(case, blueprint_by_artifact, blueprint_by_tech)
        if missing:
            continue
        remaining += 1
    return remaining


def build_curate_summary(
    cases: list[dict[str, Any]],
    *,
    force: bool,
    blueprint_by_artifact: dict[str, str] | None,
    blueprint_by_tech: dict[str, str] | None,
    max_cases: int,
    attempted_this_run: int,
    skipped_complete: int,
    stopped_reason: str | None,
) -> dict[str, Any]:
    summary = {
        "total": len(cases),
        **curation_status_counts(cases),
        "max_cases": max_cases,
        "attempted_this_run": attempted_this_run,
        "skipped_complete": skipped_complete,
        "remaining_eligible": count_curate_remaining_eligible_cases(
            cases,
            force=force,
            blueprint_by_artifact=blueprint_by_artifact,
            blueprint_by_tech=blueprint_by_tech,
        ),
    }
    if stopped_reason is not None:
        summary["stopped_reason"] = stopped_reason
    return summary


def persist_curate_checkpoint(
    run_dir: Path,
    run_doc: dict[str, Any],
    cases: list[dict[str, Any]],
    *,
    status: str,
    backend: str,
    prompt_version: str,
    model: str,
    force: bool,
    blueprint_by_artifact: dict[str, str] | None,
    blueprint_by_tech: dict[str, str] | None,
    started_at: str,
    max_cases: int,
    attempted_this_run: int,
    skipped_complete: int,
    stopped_reason: str | None,
    completed_at: str | None = None,
) -> dict[str, Any]:
    save_cases(run_dir, cases)

    curate_state: dict[str, Any] = {
        "status": status,
        "started_at": started_at,
        "updated_at": iso_now(),
        "backend": backend,
        "prompt_version": prompt_version,
        "model": model,
        "summary": build_curate_summary(
            cases,
            force=force,
            blueprint_by_artifact=blueprint_by_artifact,
            blueprint_by_tech=blueprint_by_tech,
            max_cases=max_cases,
            attempted_this_run=attempted_this_run,
            skipped_complete=skipped_complete,
            stopped_reason=stopped_reason,
        ),
    }
    if completed_at is not None:
        curate_state["completed_at"] = completed_at

    run_doc["updated_at"] = iso_now()
    run_doc.setdefault("state", {})["curate"] = curate_state
    save_run(run_dir, run_doc)
    return curate_state


def finalize_curate_checkpoint(
    run_dir: Path,
    run_doc: dict[str, Any],
    cases: list[dict[str, Any]],
    *,
    backend: str,
    prompt_version: str,
    model: str,
    force: bool,
    blueprint_by_artifact: dict[str, str] | None,
    blueprint_by_tech: dict[str, str] | None,
    started_at: str,
    max_cases: int,
    attempted_this_run: int,
    skipped_complete: int,
    stopped_reason: str | None,
) -> dict[str, Any]:
    summary = build_curate_summary(
        cases,
        force=force,
        blueprint_by_artifact=blueprint_by_artifact,
        blueprint_by_tech=blueprint_by_tech,
        max_cases=max_cases,
        attempted_this_run=attempted_this_run,
        skipped_complete=skipped_complete,
        stopped_reason=stopped_reason,
    )
    final_status = "complete"
    if summary["failed"] > 0 or summary["remaining_eligible"] > 0 or stopped_reason is not None:
        final_status = "partial"

    return persist_curate_checkpoint(
        run_dir,
        run_doc,
        cases,
        status=final_status,
        backend=backend,
        prompt_version=prompt_version,
        model=model,
        force=force,
        blueprint_by_artifact=blueprint_by_artifact,
        blueprint_by_tech=blueprint_by_tech,
        started_at=started_at,
        max_cases=max_cases,
        attempted_this_run=attempted_this_run,
        skipped_complete=skipped_complete,
        stopped_reason=stopped_reason,
        completed_at=iso_now(),
    )


@dataclass
class SessionSummary:
    path: Path
    tree: ET.ElementTree

    def session_genome(self) -> str | None:
        genome = str(self.tree.getroot().attrib.get("genome", "")).strip()
        return genome or None

    def _resources(self) -> list[ET.Element]:
        root = self.tree.getroot()
        resources = root.find("Resources")
        if resources is None:
            return []
        return list(resources.findall("Resource"))

    def _panels(self) -> list[ET.Element]:
        root = self.tree.getroot()
        return [node for node in root.findall("Panel")]

    def has_tech(self, tech: str) -> bool:
        for track in self.iter_tracks():
            if self.track_matches_tech(track, tech):
                return True
        for resource in self._resources():
            path = resource.attrib.get("path", "")
            if detect_tech(path, tech):
                return True
        return False

    def iter_tracks(self) -> list[ET.Element]:
        tracks: list[ET.Element] = []
        for panel in self._panels():
            tracks.extend(panel.findall("Track"))
        return tracks

    @staticmethod
    def track_text(track: ET.Element) -> str:
        return " ".join(
            [
                track.attrib.get("name", ""),
                track.attrib.get("id", ""),
                track.attrib.get("attributeKey", ""),
                track.attrib.get("clazz", ""),
            ]
        )

    @staticmethod
    def track_resource_uris(track: ET.Element) -> set[str]:
        uris: set[str] = set()
        for attr in ("id",):
            value = track.attrib.get(attr)
            if not value:
                continue
            normalized = normalize_resource_uri(value)
            uris.add(normalized)
            if normalized.endswith("_coverage"):
                uris.add(normalized[: -len("_coverage")])
        return uris

    @classmethod
    def track_matches_resource_uris(cls, track: ET.Element, keep_resource_uris: set[str]) -> bool:
        if not keep_resource_uris:
            return False
        if cls.track_resource_uris(track) & keep_resource_uris:
            return True

        attribute_key = normalize_resource_uri(track.attrib.get("attributeKey", ""))
        if attribute_key and attribute_key in keep_resource_uris:
            return True

        track_id = normalize_resource_uri(track.attrib.get("id", ""))
        if track_id:
            for resource_uri in keep_resource_uris:
                if track_id.startswith(resource_uri + "_"):
                    return True
        return False

    def track_matches_tech(self, track: ET.Element, tech: str) -> bool:
        return detect_tech(self.track_text(track), tech)

    def first_bam_for_tech(self, tech: str) -> str | None:
        for resource in self._resources():
            path = resource.attrib.get("path", "")
            rtype = (resource.attrib.get("type", "") or "").lower()
            if rtype in {"bam", "cram"} and detect_tech(path, tech):
                return normalize_resource_uri(path)
        return None

    def unresolved_alignment_resources(self) -> list[str]:
        unresolved: list[str] = []
        for resource in self._resources():
            path = resource.attrib.get("path", "")
            rtype = (resource.attrib.get("type", "") or "").lower()
            if rtype not in {"bam", "cram"}:
                continue
            if not path:
                unresolved.append("<empty path>")
                continue
            if not is_streamable_or_existing_path(path):
                unresolved.append(path)
        return unresolved

    @staticmethod
    def prune_empty_panels(root: ET.Element) -> None:
        for panel in list(root.findall("Panel")):
            if panel.findall("Track"):
                continue
            root.remove(panel)

        panel_layout = root.find("PanelLayout")
        if panel_layout is not None:
            root.remove(panel_layout)

    def write_filtered_session(
        self,
        tech: str,
        out_path: Path,
        *,
        keep_variant_tracks: bool = True,
        keep_unknown_benchmark_tracks: bool = True,
    ) -> None:
        filtered = ET.fromstring(ET.tostring(self.tree.getroot(), encoding="unicode"))

        kept_track_ids: set[str] = set()

        for panel in filtered.findall("Panel"):
            kept_tracks: list[ET.Element] = []
            for track in list(panel.findall("Track")):
                clazz = track.attrib.get("clazz", "")
                ttext = self.track_text(track)
                keep = False
                if "AlignmentTrack" in clazz or "CoverageTrack" in clazz:
                    keep = detect_tech(ttext, tech)
                elif "VariantTrack" in clazz:
                    keep = keep_variant_tracks
                elif "SequenceTrack" in clazz:
                    # Keep only reference sequence track. Drop other feature tracks
                    # to avoid loading unrelated remote resources during batch runs.
                    keep = True
                elif "FeatureTrack" in clazz:
                    keep = False
                else:
                    # Keep unknown tracks if they are clearly benchmark context.
                    name = track.attrib.get("name", "").lower()
                    if keep_unknown_benchmark_tracks and "benchmark" in name:
                        keep = True
                if keep:
                    for attr in ("id",):
                        value = track.attrib.get(attr)
                        if value:
                            normalized = normalize_resource_uri(value)
                            track.attrib[attr] = normalized
                            kept_track_ids.add(normalized)
                    kept_tracks.append(track)
            panel[:] = kept_tracks

        resources_node = filtered.find("Resources")
        if resources_node is not None:
            kept_resources: list[ET.Element] = []
            for resource in list(resources_node.findall("Resource")):
                path = resource.attrib.get("path", "")
                rtype = (resource.attrib.get("type", "") or "").lower()
                normalized_path = normalize_resource_uri(path) if path else ""
                normalized_index = normalize_resource_uri(resource.attrib.get("index", "")) if resource.attrib.get("index") else ""

                keep = False
                if rtype in {"bam", "cram"}:
                    keep = detect_tech(path, tech)
                else:
                    # Keep only resources directly referenced by retained tracks.
                    if normalized_path and normalized_path in kept_track_ids:
                        keep = True

                if not keep:
                    continue

                if normalized_path:
                    resource.attrib["path"] = normalized_path
                if normalized_index:
                    resource.attrib["index"] = normalized_index

                if rtype in {"bam", "cram"}:
                    inferred = infer_index_uri(normalized_path, rtype)
                    if inferred and not resource.attrib.get("index"):
                        resource.attrib["index"] = inferred

                kept_resources.append(resource)

            resources_node[:] = kept_resources

        self.prune_empty_panels(filtered)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        ET.ElementTree(filtered).write(out_path, encoding="utf-8", xml_declaration=False)

    def write_filtered_session_from_keep_uris(self, keep_resource_uris: set[str], out_path: Path) -> None:
        filtered = ET.fromstring(ET.tostring(self.tree.getroot(), encoding="unicode"))
        kept_track_resource_uris: set[str] = set()

        for panel in filtered.findall("Panel"):
            kept_tracks: list[ET.Element] = []
            for track in list(panel.findall("Track")):
                clazz = track.attrib.get("clazz", "")
                keep = False
                if "SequenceTrack" in clazz:
                    keep = True
                else:
                    keep = self.track_matches_resource_uris(track, keep_resource_uris)

                if not keep:
                    continue

                for attr in ("id",):
                    value = track.attrib.get(attr)
                    if value:
                        track.attrib[attr] = normalize_resource_uri(value)
                kept_track_resource_uris.update(self.track_resource_uris(track) & keep_resource_uris)
                kept_tracks.append(track)
            panel[:] = kept_tracks

        resources_node = filtered.find("Resources")
        if resources_node is not None:
            kept_resources: list[ET.Element] = []
            for resource in list(resources_node.findall("Resource")):
                path = resource.attrib.get("path", "")
                rtype = (resource.attrib.get("type", "") or "").lower()
                normalized_path = normalize_resource_uri(path) if path else ""
                normalized_index = (
                    normalize_resource_uri(resource.attrib.get("index", "")) if resource.attrib.get("index") else ""
                )

                keep = normalized_path in keep_resource_uris or normalized_path in kept_track_resource_uris
                if not keep:
                    continue

                if normalized_path:
                    resource.attrib["path"] = normalized_path
                if normalized_index:
                    resource.attrib["index"] = normalized_index

                if rtype in {"bam", "cram"}:
                    inferred = infer_index_uri(normalized_path, rtype)
                    if inferred and not resource.attrib.get("index"):
                        resource.attrib["index"] = inferred

                kept_resources.append(resource)

            resources_node[:] = kept_resources

        out_path.parent.mkdir(parents=True, exist_ok=True)
        ET.ElementTree(filtered).write(out_path, encoding="utf-8", xml_declaration=False)


def parse_session(path: Path) -> SessionSummary:
    try:
        tree = ET.parse(path)
    except ET.ParseError as exc:
        raise CurationError(f"Failed to parse session XML {path}: {exc}") from exc
    return SessionSummary(path=path, tree=tree)


def locus_uses_assembly_space(locus: str | None) -> bool:
    if not locus:
        return False
    chrom = str(locus).split(":", 1)[0].strip().upper()
    return chrom.endswith("_MATERNAL") or chrom.endswith("_PATERNAL")


def genome_looks_like_grch38(genome: str | None) -> bool:
    if genome is None:
        return False
    normalized = str(genome).strip().lower()
    return normalized in {"hg38", "grch38"} or "hg38" in normalized or "grch38" in normalized


def validate_session_genomes_for_cases(
    cases: list[dict[str, Any]],
    session_validation: dict[str, SessionSummary],
) -> None:
    messages: list[str] = []
    for view in ("mat", "pat"):
        summary = session_validation[view]
        genome = summary.session_genome()
        if not genome_looks_like_grch38(genome):
            continue
        example_locus = next((case["loci"].get(view) for case in cases if locus_uses_assembly_space(case["loci"].get(view))), None)
        if not example_locus:
            continue
        messages.append(
            f"{view} session genome is {genome!r} but loci look assembly-space (example {example_locus}). "
            "Use an assembly-space session instead of a GRCh38 session; the same combined assembly session can be used for both mat and pat."
        )

    if messages:
        raise CurationError(" ".join(messages))


def run_dir_path(runs_dir: Path, run_id: str) -> Path:
    return runs_dir / run_id


def run_paths(run_dir: Path) -> dict[str, Path]:
    return {
        "run_json": run_dir / "run.json",
        "cases_jsonl": run_dir / "state" / "cases.jsonl",
        "logs_dir": run_dir / "logs",
        "input_dir": run_dir / "inputs",
        "derived_sessions_dir": run_dir / "derived_sessions",
        "artifacts_dir": run_dir / "artifacts",
        "batches_dir": run_dir / "artifacts" / "batch_scripts",
        "snapshots_dir": run_dir / "artifacts" / "snapshots",
        "fallback_dir": run_dir / "artifacts" / "fallback",
        "batch_root": run_dir / "batch",
        "batch_requests_dir": run_dir / "batch" / "requests",
        "batch_results_dir": run_dir / "batch" / "results",
    }


def load_run(run_dir: Path) -> dict[str, Any]:
    paths = run_paths(run_dir)
    if not paths["run_json"].exists():
        raise CurationError(f"Run does not exist: {run_dir}")
    return read_json(paths["run_json"])


def save_run(run_dir: Path, run_doc: dict[str, Any]) -> None:
    write_json(run_paths(run_dir)["run_json"], run_doc)


def load_cases(run_dir: Path) -> list[dict[str, Any]]:
    return read_jsonl(run_paths(run_dir)["cases_jsonl"])


def save_cases(run_dir: Path, cases: list[dict[str, Any]]) -> None:
    write_jsonl(run_paths(run_dir)["cases_jsonl"], cases)


def parse_tsv_rows(tsv_path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with tsv_path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise CurationError(f"TSV is missing header row: {tsv_path}")
        missing = [col for col in REQUIRED_COLUMNS if col not in reader.fieldnames]
        if missing:
            raise CurationError(f"TSV missing required columns: {', '.join(missing)}")
        rows: list[dict[str, str]] = []
        for row in reader:
            rows.append({k: (v if v is not None else "") for k, v in row.items()})
    return rows, reader.fieldnames


def make_case(row: dict[str, str], row_index: int) -> dict[str, Any]:
    key = "|".join([row.get("CHROM", ""), row.get("POS", ""), row.get("END", ""), row.get("SVTYPE", ""), row.get("INFO", "")])
    case_id = f"case_{row_index:05d}_{slug_hash(key)}"

    grch38_start = row.get("GRCh38_start", row.get("POS", ""))
    grch38_end = row.get("GRCh38_end", row.get("END", ""))

    case = {
        "case_id": case_id,
        "row_index": row_index,
        "input": row,
        "loci": {
            "ref": to_locus(row.get("GRCh38_chr", row.get("CHROM", "")), grch38_start, grch38_end),
            "mat": to_locus(row.get("mat_chr", ""), row.get("mat_start", ""), row.get("mat_end", "")),
            "pat": to_locus(row.get("pat_chr", ""), row.get("pat_start", ""), row.get("pat_end", "")),
        },
        "evidence": {
            "artifacts": {},
            "evidence_flags": {"element_missing": False},
            "render": {
                "status": "pending",
                "updated_at": iso_now(),
                "errors": [],
                "attempts": 0,
            },
        },
        "curation": {
            "status": "pending",
            "updated_at": None,
            "error": None,
            "result": None,
        },
    }
    return case


def cmd_import(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_id = args.run_id.strip()
    if not run_id:
        raise CurationError("--run-id cannot be empty")

    run_dir = run_dir_path(runs_dir, run_id)
    paths = run_paths(run_dir)

    if paths["run_json"].exists() and not args.force:
        raise CurationError(f"Run already exists: {run_dir}. Use --force to overwrite.")

    if run_dir.exists() and args.force:
        shutil.rmtree(run_dir)

    ensure_dir(run_dir)
    for key in ["state", "logs_dir", "input_dir", "derived_sessions_dir", "artifacts_dir", "batches_dir", "snapshots_dir", "fallback_dir"]:
        ensure_dir(paths[key] if key in paths else run_dir / key)
    ensure_dir(paths["batch_root"])
    ensure_dir(paths["batch_requests_dir"])
    ensure_dir(paths["batch_results_dir"])

    sampled_tsv = Path(args.sampled_tsv).resolve()
    ref_session = Path(args.ref_session).resolve()
    mat_session = Path(args.mat_session).resolve()
    pat_session = Path(args.pat_session).resolve()
    session_manifest = Path(args.session_manifest).resolve() if args.session_manifest else None
    comparison_vcf = Path(args.comparison_vcf).resolve() if args.comparison_vcf else None
    comparison_vcf_index = Path(args.comparison_vcf_index).resolve() if args.comparison_vcf_index else None

    if not sampled_tsv.exists():
        raise CurationError(f"Sampled TSV not found: {sampled_tsv}")
    for session in [ref_session, mat_session, pat_session]:
        if not session.exists():
            raise CurationError(f"Session XML not found: {session}")
    if session_manifest:
        if not session_manifest.exists():
            raise CurationError(f"Session manifest not found: {session_manifest}")
        load_session_manifest(session_manifest)
    if comparison_vcf and not comparison_vcf.exists():
        raise CurationError(f"Comparison VCF not found: {comparison_vcf}")
    if comparison_vcf_index and not comparison_vcf_index.exists():
        raise CurationError(f"Comparison VCF index not found: {comparison_vcf_index}")
    if comparison_vcf_index and not comparison_vcf:
        raise CurationError("--comparison-vcf-index requires --comparison-vcf")

    rows, fieldnames = parse_tsv_rows(sampled_tsv)
    if not rows:
        raise CurationError("TSV has no data rows")

    copied = {
        "sampled_tsv": paths["input_dir"] / sampled_tsv.name,
        "ref_session": paths["input_dir"] / ref_session.name,
        "mat_session": paths["input_dir"] / mat_session.name,
        "pat_session": paths["input_dir"] / pat_session.name,
        "session_manifest": None,
        "comparison_vcf": None,
        "comparison_vcf_index": None,
    }
    shutil.copy2(sampled_tsv, copied["sampled_tsv"])
    shutil.copy2(ref_session, copied["ref_session"])
    shutil.copy2(mat_session, copied["mat_session"])
    shutil.copy2(pat_session, copied["pat_session"])
    if session_manifest:
        copied["session_manifest"] = paths["input_dir"] / session_manifest.name
        shutil.copy2(session_manifest, copied["session_manifest"])
    if comparison_vcf:
        copied["comparison_vcf"] = paths["input_dir"] / comparison_vcf.name
        shutil.copy2(comparison_vcf, copied["comparison_vcf"])
    if comparison_vcf_index:
        copied["comparison_vcf_index"] = paths["input_dir"] / comparison_vcf_index.name
        shutil.copy2(comparison_vcf_index, copied["comparison_vcf_index"])

    session_validation = {
        "ref": parse_session(copied["ref_session"]),
        "mat": parse_session(copied["mat_session"]),
        "pat": parse_session(copied["pat_session"]),
    }
    unresolved_by_view: dict[str, list[str]] = {}
    for view, summary in session_validation.items():
        unresolved = summary.unresolved_alignment_resources()
        if unresolved:
            unresolved_by_view[view] = unresolved

    if unresolved_by_view and not args.allow_unresolved_resource_paths:
        details = []
        for view, unresolved in unresolved_by_view.items():
            details.append(f"{view}: " + "; ".join(unresolved))
        message = "Session has unresolved BAM/CRAM paths. Use streamable URLs (https/ftp/s3/gs) or existing local files. "
        message += "Details -> " + " | ".join(details)
        raise CurationError(message)

    cases = [make_case(row, idx + 1) for idx, row in enumerate(rows)]
    validate_session_genomes_for_cases(cases, session_validation)
    save_cases(run_dir, cases)

    run_doc = {
        "schema_version": "0.1",
        "run_id": run_id,
        "created_at": iso_now(),
        "updated_at": iso_now(),
        "inputs": {
            "sampled_tsv": str(copied["sampled_tsv"]),
            "ref_session": str(copied["ref_session"]),
            "mat_session": str(copied["mat_session"]),
            "pat_session": str(copied["pat_session"]),
            "session_manifest": str(copied["session_manifest"]) if copied["session_manifest"] else None,
            "comparison_vcf": str(copied["comparison_vcf"]) if copied["comparison_vcf"] else None,
            "comparison_vcf_index": str(copied["comparison_vcf_index"]) if copied["comparison_vcf_index"] else None,
            "fields": fieldnames,
            "unresolved_alignment_resources": unresolved_by_view,
        },
        "state": {
            "import": {
                "status": "complete",
                "case_count": len(cases),
                "completed_at": iso_now(),
            },
            "render": {"status": "pending", "completed_at": None},
            "curate": {"status": "pending", "completed_at": None},
            "curate_batch": {"status": "pending", "completed_at": None},
            "export": {"status": "pending", "completed_at": None},
        },
    }
    save_run(run_dir, run_doc)

    print(json.dumps({"ok": True, "run_id": run_id, "run_dir": str(run_dir), "case_count": len(cases)}, indent=2))
    return 0


@dataclass
class RenderTask:
    case_id: str
    view: str
    tech: str
    locus: str
    session_path: Path
    batch_path: Path
    snapshot_dir: Path
    snapshot_name: str
    snapshot_key: str


@dataclass
class RenderBatchJob:
    view: str
    tech: str
    session_genome: str | None
    session_path: Path
    batch_path: Path
    snapshot_dir: Path
    tasks: list[RenderTask]


def build_batch_script(job: RenderBatchJob) -> list[str]:
    lines = ["new"]
    if job.session_genome:
        lines.append(f"genome {job.session_genome}")
    lines.extend(
        [
            f"load {job.session_path}",
            f"snapshotDirectory {job.snapshot_dir}",
            "maxPanelHeight 1600",
        ]
    )
    for task in job.tasks:
        lines.extend(
            [
                f"goto {task.locus}",
                "sort base",
                "collapse",
                f"snapshot {task.snapshot_name}",
            ]
        )
    lines.append("exit")
    return lines


def write_batch(job: RenderBatchJob) -> None:
    job.batch_path.parent.mkdir(parents=True, exist_ok=True)
    lines = build_batch_script(job)
    job.batch_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_igv_batch(igv_cmd: str, batch_path: Path, timeout_sec: int, igv_heap_gb: int | None = None) -> tuple[int, str, str]:
    cmd_parts = shlex.split(igv_cmd)
    cmd = cmd_parts + ["-b", str(batch_path)]
    env = None
    temp_home_ctx: tempfile.TemporaryDirectory[str] | None = None
    try:
        if igv_heap_gb is not None:
            temp_home_ctx = tempfile.TemporaryDirectory(prefix="curate_sv_igv_home_")
            igv_dir = Path(temp_home_ctx.name) / ".igv"
            igv_dir.mkdir(parents=True, exist_ok=True)
            (igv_dir / "java_arguments").write_text(f"-Xmx{igv_heap_gb}g\n", encoding="utf-8")
            env = os.environ.copy()
            env["HOME"] = temp_home_ctx.name

        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec, check=False, env=env)
        return proc.returncode, proc.stdout, proc.stderr
    finally:
        if temp_home_ctx is not None:
            temp_home_ctx.cleanup()


def run_tview_fallback(
    fallback_path: Path,
    bam_path: str | None,
    locus: str,
    tview_reference: str | None,
    timeout_sec: int,
) -> tuple[bool, str]:
    if bam_path is None:
        return False, "No BAM/CRAM path found for fallback"
    if tview_reference is None:
        return False, "No tview reference configured"

    samtools = shutil.which("samtools")
    if samtools is None:
        return False, "samtools not found"

    # tview can require local reference; this fallback is best-effort.
    cmd = [
        samtools,
        "tview",
        "-d",
        "T",
        "-p",
        locus,
        bam_path,
        tview_reference,
    ]

    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec, check=False)
    except Exception as exc:  # noqa: BLE001
        return False, f"tview execution failed: {exc}"

    fallback_path.parent.mkdir(parents=True, exist_ok=True)
    content = []
    content.append(f"# samtools tview fallback for locus {locus}")
    content.append(f"# command: {' '.join(cmd)}")
    content.append(f"# return_code: {proc.returncode}")
    if proc.stdout:
        content.append("\n## stdout\n")
        content.append(proc.stdout)
    if proc.stderr:
        content.append("\n## stderr\n")
        content.append(proc.stderr)
    fallback_path.write_text("\n".join(content), encoding="utf-8")

    return proc.returncode == 0, f"tview return code {proc.returncode}"


def cmd_render(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    paths = run_paths(run_dir)

    cases = load_cases(run_dir)
    if not cases:
        raise CurationError("Run has no cases; import first")

    sessions = {
        "ref": parse_session(Path(run_doc["inputs"]["ref_session"])),
        "mat": parse_session(Path(run_doc["inputs"]["mat_session"])),
        "pat": parse_session(Path(run_doc["inputs"]["pat_session"])),
    }

    if args.profile != PROFILE_PACBIO_CORE:
        raise CurationError(f"Unsupported profile: {args.profile}")
    if args.igv_heap_gb is not None and args.igv_heap_gb <= 0:
        raise CurationError("--igv-heap-gb must be a positive integer")

    derived_sessions: dict[tuple[str, str], Path] = {}
    session_genome_by_view_tech: dict[tuple[str, str], str | None] = {}
    techs = ["pacbio"]
    if args.include_element_long:
        techs.append("element_long")

    session_manifest_path: Path | None = None
    if args.session_manifest:
        session_manifest_path = Path(args.session_manifest).resolve()
        if not session_manifest_path.exists():
            raise CurationError(f"Session manifest not found: {session_manifest_path}")
    elif run_doc.get("inputs", {}).get("session_manifest"):
        session_manifest_path = Path(run_doc["inputs"]["session_manifest"])
        if not session_manifest_path.exists():
            raise CurationError(f"Session manifest not found: {session_manifest_path}")

    manifest_doc: dict[str, Any] | None = None
    manifest_blueprints: dict[str, str] = {}
    manifest_keep_uris_by_tech: dict[str, set[str]] = {}
    artifact_blueprints: dict[str, str] = {}
    if session_manifest_path is not None:
        manifest_doc = load_session_manifest(session_manifest_path)
        manifest_blueprints = manifest_blueprints_for_render(args.profile, techs, manifest_doc)
        manifest_keep_uris_by_tech = {
            tech: resolve_manifest_keep_uris(manifest_doc, blueprint_id)
            for tech, blueprint_id in manifest_blueprints.items()
        }
        run_doc.setdefault("inputs", {})["session_manifest"] = str(session_manifest_path)

    tech_available: dict[tuple[str, str], bool] = {}
    bam_by_view_tech: dict[tuple[str, str], str | None] = {}

    for view, summary in sessions.items():
        for tech in techs:
            available = summary.has_tech(tech)
            tech_available[(view, tech)] = available
            bam_by_view_tech[(view, tech)] = summary.first_bam_for_tech(tech)
            if not available:
                continue
            out_session = paths["derived_sessions_dir"] / f"{view}_{tech}.xml"
            keep_uris = manifest_keep_uris_by_tech.get(tech)
            artifact_key = artifact_key_for(view, tech)
            if args.tech_evidence_only:
                summary.write_filtered_session(
                    tech,
                    out_session,
                    keep_variant_tracks=False,
                    keep_unknown_benchmark_tracks=False,
                )
            elif keep_uris is not None and genome_looks_like_grch38(summary.session_genome()):
                summary.write_filtered_session_from_keep_uris(keep_uris, out_session)
                artifact_blueprints[artifact_key] = manifest_blueprints[tech]
            else:
                summary.write_filtered_session(tech, out_session)
            derived_sessions[(view, tech)] = out_session
            session_genome_by_view_tech[(view, tech)] = summary.session_genome()

    tasks: list[RenderTask] = []

    for case in cases:
        render = case["evidence"]["render"]
        render["errors"] = []
        render["attempts"] = 0

        for view in ["ref", "mat", "pat"]:
            locus = case["loci"].get(view)
            if not locus:
                render["errors"].append(f"missing locus for view {view}")
                continue

            # PacBio required
            pac_key = (view, "pacbio")
            if not tech_available.get(pac_key, False):
                render["errors"].append(f"missing pacbio track in {view} session")
                continue

            snapshot_name = f"{case['case_id']}_{view}_pacbio.png"
            snapshot_key = f"{view}_pacbio"
            snapshot_path = paths["snapshots_dir"] / snapshot_name
            case["evidence"]["artifacts"][snapshot_key] = str(snapshot_path)

            if snapshot_path.exists() and not args.force:
                continue

            task = RenderTask(
                case_id=case["case_id"],
                view=view,
                tech="pacbio",
                locus=locus,
                session_path=derived_sessions[pac_key],
                batch_path=paths["batches_dir"] / f"{case['case_id']}_{view}_pacbio.batch.txt",
                snapshot_dir=paths["snapshots_dir"],
                snapshot_name=snapshot_name,
                snapshot_key=snapshot_key,
            )
            tasks.append(task)

            # Optional element long
            if args.include_element_long:
                element_key = (view, "element_long")
                e_snapshot_name = f"{case['case_id']}_{view}_element_long.png"
                e_snapshot_key = f"{view}_element_long"
                e_snapshot_path = paths["snapshots_dir"] / e_snapshot_name
                case["evidence"]["artifacts"][e_snapshot_key] = str(e_snapshot_path)

                if not tech_available.get(element_key, False):
                    case["evidence"]["evidence_flags"]["element_missing"] = True
                    continue

                if e_snapshot_path.exists() and not args.force:
                    continue

                task = RenderTask(
                    case_id=case["case_id"],
                    view=view,
                    tech="element_long",
                    locus=locus,
                    session_path=derived_sessions[element_key],
                    batch_path=paths["batches_dir"] / f"{case['case_id']}_{view}_element_long.batch.txt",
                    snapshot_dir=paths["snapshots_dir"],
                    snapshot_name=e_snapshot_name,
                    snapshot_key=e_snapshot_key,
                )
                tasks.append(task)

    tasks_by_group: dict[tuple[str, str], list[RenderTask]] = {}
    for task in tasks:
        tasks_by_group.setdefault((task.view, task.tech), []).append(task)

    jobs: list[RenderBatchJob] = []
    for (view, tech), group_tasks in tasks_by_group.items():
        jobs.append(
            RenderBatchJob(
                view=view,
                tech=tech,
                session_genome=session_genome_by_view_tech.get((view, tech)),
                session_path=group_tasks[0].session_path,
                batch_path=paths["batches_dir"] / f"{view}_{tech}.batch.txt",
                snapshot_dir=paths["snapshots_dir"],
                tasks=group_tasks,
            )
        )

    for job in jobs:
        write_batch(job)

    def run_job(job: RenderBatchJob) -> dict[str, Any]:
        attempts = 0
        error = None
        stdout = ""
        stderr = ""
        expected_paths = [job.snapshot_dir / task.snapshot_name for task in job.tasks]

        for _ in range(args.retries + 1):
            attempts += 1
            try:
                rc, out, err = run_igv_batch(
                    args.igv_cmd,
                    job.batch_path,
                    args.timeout_sec,
                    igv_heap_gb=args.igv_heap_gb,
                )
                stdout = out
                stderr = err
                present = sum(1 for path in expected_paths if path.exists())
                if rc == 0 and present == len(expected_paths):
                    return {
                        "job": job,
                        "ok": True,
                        "attempts": attempts,
                        "error": None,
                        "stdout": stdout,
                        "stderr": stderr,
                    }
                error = f"IGV exited {rc}; snapshots present={present}/{len(expected_paths)}"
            except subprocess.TimeoutExpired:
                error = f"IGV timed out after {args.timeout_sec}s"
            except Exception as exc:  # noqa: BLE001
                error = f"IGV failed: {exc}"

        return {
            "job": job,
            "ok": False,
            "attempts": attempts,
            "error": error,
            "stdout": stdout,
            "stderr": stderr,
        }

    case_by_id = {case["case_id"]: case for case in cases}

    if jobs:
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as executor:
            futures = [executor.submit(run_job, job) for job in jobs]
            for future in as_completed(futures):
                result = future.result()
                job: RenderBatchJob = result["job"]

                for task in job.tasks:
                    case = case_by_id[task.case_id]
                    render = case["evidence"]["render"]
                    render["attempts"] += result["attempts"]

                    snapshot_path = task.snapshot_dir / task.snapshot_name
                    if snapshot_path.exists():
                        case["evidence"]["artifacts"][task.snapshot_key] = str(snapshot_path)
                        continue

                    fallback_info = None
                    if args.enable_tview_fallback:
                        fallback_path = paths["fallback_dir"] / f"{task.case_id}_{task.view}_{task.tech}.tview.txt"
                        ok, msg = run_tview_fallback(
                            fallback_path=fallback_path,
                            bam_path=bam_by_view_tech.get((task.view, task.tech)),
                            locus=task.locus,
                            tview_reference=args.tview_reference or os.getenv("CURATE_SV_TVIEW_REF"),
                            timeout_sec=max(10, args.timeout_sec // 2),
                        )
                        fallback_info = {"ok": ok, "message": msg, "path": str(fallback_path)}

                    render["errors"].append(
                        f"{task.snapshot_key}: {result['error']}"
                    )
                    if fallback_info:
                        render["errors"].append(
                            f"{task.snapshot_key} fallback: {fallback_info['message']}"
                        )

    for case in cases:
        render = case["evidence"]["render"]
        missing_required: list[str] = []
        for key in ["ref_pacbio", "mat_pacbio", "pat_pacbio"]:
            path = case["evidence"]["artifacts"].get(key)
            if not path or not Path(path).exists():
                missing_required.append(key)

        if missing_required:
            render["status"] = "failed"
            render["errors"].append("missing required artifacts: " + ", ".join(missing_required))
        elif render["errors"]:
            render["status"] = "partial"
        else:
            render["status"] = "complete"
        render["updated_at"] = iso_now()

    save_cases(run_dir, cases)

    complete = sum(1 for case in cases if case["evidence"]["render"]["status"] == "complete")
    failed = sum(1 for case in cases if case["evidence"]["render"]["status"] == "failed")

    run_doc["updated_at"] = iso_now()
    run_doc["state"]["render"] = {
        "status": "complete" if failed == 0 else "partial",
        "completed_at": iso_now(),
        "summary": {
            "total": len(cases),
            "complete": complete,
            "failed": failed,
            "tasks": len(tasks),
            "session_manifest": str(session_manifest_path) if session_manifest_path else None,
            "manifest_blueprints": manifest_blueprints,
            "artifact_blueprints": artifact_blueprints,
            "track_mode": "tech_evidence_only" if args.tech_evidence_only else "full",
        },
    }
    save_run(run_dir, run_doc)

    print(json.dumps(run_doc["state"]["render"], indent=2))
    return 0


def _encode_image_data_url(path: Path) -> str:
    mime = "image/png"
    raw = path.read_bytes()
    encoded = base64.b64encode(raw).decode("ascii")
    return f"data:{mime};base64,{encoded}"


def _extract_openai_json(response_json: dict[str, Any]) -> dict[str, Any]:
    # chat.completions response
    if "choices" in response_json:
        choices = response_json.get("choices", [])
        if not choices:
            raise CurationError("OpenAI response missing choices")
        message = choices[0].get("message", {})
        content = message.get("content", "")
        if isinstance(content, list):
            # multimodal responses may return list of chunks.
            parts = []
            for item in content:
                if isinstance(item, dict) and item.get("type") in {"text", "output_text"}:
                    parts.append(item.get("text", ""))
            content = "\n".join(parts).strip()
        if not isinstance(content, str):
            raise CurationError("OpenAI content is not text")
        return json.loads(content)

    # responses API style fallback
    output = response_json.get("output", [])
    texts: list[str] = []
    for item in output:
        for chunk in item.get("content", []):
            if chunk.get("type") in {"output_text", "text"}:
                texts.append(chunk.get("text", ""))
    if not texts:
        raise CurationError("OpenAI response missing output text")
    return json.loads("\n".join(texts))


def decision_json_schema() -> dict[str, Any]:
    return {
        "name": "sv_curation_result",
        "strict": True,
        "schema": {
            "type": "object",
            "properties": {
                "decision": {
                    "type": "string",
                    "enum": sorted(list(DECISIONS)),
                },
                "rationale_text": {"type": "string", "minLength": 20},
                "evidence_summary": {"type": "string", "minLength": 10},
                "confidence_note": {"type": "string", "minLength": 3},
            },
            "required": ["decision", "rationale_text", "evidence_summary", "confidence_note"],
            "additionalProperties": False,
        },
    }


def get_system_prompt() -> str:
    return (
        "You are curating structural variant discrepancies. "
        "Given SV metadata and sequencing evidence images, choose exactly one decision: "
        "benchmark_correct, comparison_correct, or unsure. "
        "Each evidence image is preceded by a text label describing view, technology, locus, artifact key, and blueprint. "
        "Use those labels explicitly instead of relying on image order alone. "
        "Compare ref, mat, and pat evidence separately, then reconcile them into a single decision. "
        "If evidence is conflicting or low quality, choose unsure."
    )


def collect_case_evidence(
    case: dict[str, Any],
    blueprint_by_artifact: dict[str, str] | None = None,
    blueprint_by_tech: dict[str, str] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[str]]:
    required_items: list[dict[str, Any]] = []
    optional_items: list[dict[str, Any]] = []
    missing: list[str] = []
    blueprint_by_artifact = blueprint_by_artifact or {}
    blueprint_by_tech = blueprint_by_tech or {}
    use_artifact_blueprints = bool(blueprint_by_artifact)

    for spec in ARTIFACT_SPECS:
        artifact_key = spec["artifact_key"]
        path = case["evidence"]["artifacts"].get(artifact_key)
        blueprint_id = (
            blueprint_by_artifact.get(artifact_key)
            if use_artifact_blueprints
            else blueprint_by_tech.get(spec["technology"])
        )
        evidence_item = {
            "artifact_key": artifact_key,
            "view": spec["view"],
            "view_label": VIEW_LABELS[spec["view"]],
            "technology": spec["technology"],
            "technology_label": TECH_LABELS[spec["technology"]],
            "locus": case["loci"].get(spec["view"]),
            "required": spec["required"],
            "blueprint_id": blueprint_id,
            "path": str(Path(path)) if path else None,
        }

        if not path or not Path(path).exists():
            if spec["required"]:
                missing.append(artifact_key)
            continue

        if spec["required"]:
            required_items.append(evidence_item)
        else:
            optional_items.append(evidence_item)

    return required_items, optional_items, missing


def build_case_user_text(case: dict[str, Any], evidence_items: list[dict[str, Any]]) -> str:
    payload = {
        "case_id": case["case_id"],
        "loci": case["loci"],
        "input": case["input"],
        "evidence_panels": [
            {
                "artifact_key": item["artifact_key"],
                "view": item["view"],
                "technology": item["technology"],
                "locus": item["locus"],
                "required": item["required"],
                "blueprint_id": item["blueprint_id"],
            }
            for item in evidence_items
        ],
        "instructions": (
            "Assess whether sequencing evidence supports the benchmark callset or comparison callset for this discrepancy. "
            "Use the labeled evidence panels explicitly, compare ref/mat/pat separately, and ground the decision in visible alignment evidence plus contextual tracks."
        ),
    }
    return json.dumps(payload, ensure_ascii=False)


def build_evidence_label_text(item: dict[str, Any]) -> str:
    parts = [
        f"Evidence image: artifact_key={item['artifact_key']}",
        f"view={item['view']}",
        f"technology={item['technology_label']}",
        f"locus={item['locus'] or 'unknown'}",
    ]
    if item.get("blueprint_id"):
        parts.append(f"blueprint={item['blueprint_id']}")
    return "; ".join(parts) + "."


def build_evidence_content_items(
    evidence_items: list[dict[str, Any]], image_builder: Any
) -> list[dict[str, Any]]:
    content: list[dict[str, Any]] = []
    for item in evidence_items:
        content.append({"type": "text", "text": build_evidence_label_text(item)})
        content.append(image_builder(item))
    return content


def validate_decision_payload(result: dict[str, Any]) -> None:
    decision = result.get("decision")
    rationale = str(result.get("rationale_text", "")).strip()
    if decision not in DECISIONS:
        raise CurationError(f"Invalid decision from model: {decision}")
    if not rationale:
        raise CurationError("Model returned empty rationale_text")


def build_case_curation_result(
    case: dict[str, Any],
    result: dict[str, Any],
    model: str,
    evidence_items: list[dict[str, Any]],
    backend: str = "openai",
    prompt_version: str = "v1",
) -> dict[str, Any]:
    validate_decision_payload(result)
    return {
        "decision": result.get("decision"),
        "rationale_text": str(result.get("rationale_text", "")).strip(),
        "evidence_summary": str(result.get("evidence_summary", "")).strip(),
        "confidence_note": str(result.get("confidence_note", "")).strip(),
        "artifact_paths": {
            key: case["evidence"]["artifacts"].get(key)
            for key in [spec["artifact_key"] for spec in ARTIFACT_SPECS]
        },
        "evidence_panels": [
            {
                "artifact_key": item["artifact_key"],
                "view": item["view"],
                "technology": item["technology"],
                "locus": item["locus"],
                "required": item["required"],
                "blueprint_id": item["blueprint_id"],
                "path": item["path"],
            }
            for item in evidence_items
        ],
        "backend": backend,
        "model": model,
        "prompt_version": prompt_version,
        "created_at": iso_now(),
    }


def build_chat_completion_payload(model: str, system_prompt: str, user_text: str, content_items: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "model": model,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": [{"type": "text", "text": user_text}] + content_items},
        ],
        "response_format": {"type": "json_schema", "json_schema": decision_json_schema()},
        "temperature": 0,
    }


def openai_json_request(api_key: str, api_base: str, endpoint: str, payload: dict[str, Any], timeout_sec: int) -> dict[str, Any]:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url=api_base.rstrip("/") + endpoint,
        method="POST",
        data=data,
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {api_key}",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_sec) as response:
            body = response.read().decode("utf-8")
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise CurationError(f"OpenAI HTTP error {exc.code}: {detail}") from exc
    except urllib.error.URLError as exc:
        raise CurationError(f"OpenAI request failed: {exc}") from exc
    return json.loads(body)


def openai_get_request(api_key: str, api_base: str, endpoint: str, timeout_sec: int) -> dict[str, Any]:
    req = urllib.request.Request(
        url=api_base.rstrip("/") + endpoint,
        method="GET",
        headers={"Authorization": f"Bearer {api_key}"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_sec) as response:
            body = response.read().decode("utf-8")
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise CurationError(f"OpenAI HTTP error {exc.code}: {detail}") from exc
    except urllib.error.URLError as exc:
        raise CurationError(f"OpenAI request failed: {exc}") from exc
    return json.loads(body)


def openai_download_file_content(api_key: str, api_base: str, file_id: str, out_path: Path, timeout_sec: int) -> Path:
    req = urllib.request.Request(
        url=api_base.rstrip("/") + f"/files/{file_id}/content",
        method="GET",
        headers={"Authorization": f"Bearer {api_key}"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_sec) as response:
            data = response.read()
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise CurationError(f"OpenAI HTTP error {exc.code}: {detail}") from exc
    except urllib.error.URLError as exc:
        raise CurationError(f"OpenAI request failed: {exc}") from exc
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(data)
    return out_path


def openai_upload_batch_file(api_key: str, api_base: str, file_path: Path, timeout_sec: int) -> dict[str, Any]:
    boundary = f"----CodexBoundary{uuid.uuid4().hex}"
    sep = f"--{boundary}\r\n".encode("utf-8")
    end = f"--{boundary}--\r\n".encode("utf-8")

    payload = bytearray()
    payload.extend(sep)
    payload.extend(b'Content-Disposition: form-data; name=\"purpose\"\r\n\r\n')
    payload.extend(b"batch\r\n")
    payload.extend(sep)
    payload.extend(
        f'Content-Disposition: form-data; name=\"file\"; filename=\"{file_path.name}\"\r\n'.encode("utf-8")
    )
    payload.extend(b"Content-Type: application/jsonl\r\n\r\n")
    payload.extend(file_path.read_bytes())
    payload.extend(b"\r\n")
    payload.extend(end)

    req = urllib.request.Request(
        url=api_base.rstrip("/") + "/files",
        method="POST",
        data=bytes(payload),
        headers={
            "Authorization": f"Bearer {api_key}",
            "Content-Type": f"multipart/form-data; boundary={boundary}",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_sec) as response:
            body = response.read().decode("utf-8")
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise CurationError(f"OpenAI HTTP error {exc.code}: {detail}") from exc
    except urllib.error.URLError as exc:
        raise CurationError(f"OpenAI request failed: {exc}") from exc
    return json.loads(body)


def call_openai_chat(
    api_key: str,
    model: str,
    system_prompt: str,
    user_text: str,
    evidence_items: list[dict[str, Any]],
    timeout_sec: int,
    api_base: str,
) -> dict[str, Any]:
    content = build_evidence_content_items(
        evidence_items,
        lambda item: {
            "type": "image_url",
            "image_url": {"url": _encode_image_data_url(Path(str(item["path"])))},
        },
    )
    payload = build_chat_completion_payload(
        model=model,
        system_prompt=system_prompt,
        user_text=user_text,
        content_items=content,
    )
    parsed = openai_json_request(api_key, api_base, "/chat/completions", payload, timeout_sec)
    result = _extract_openai_json(parsed)
    validate_decision_payload(result)
    return result


def build_codex_exec_prompt(case: dict[str, Any], evidence_items: list[dict[str, Any]]) -> str:
    lines = [
        get_system_prompt(),
        "",
        "Return only JSON that matches the provided schema.",
        "Do not run shell commands or modify files.",
        "",
        "Case payload:",
        build_case_user_text(case, evidence_items),
        "",
        "Attached images are in this exact order:",
    ]
    for index, item in enumerate(evidence_items, start=1):
        lines.append(f"{index}. {build_evidence_label_text(item)}")
    return "\n".join(lines)


def call_codex_cli(
    codex_cmd: str,
    model: str,
    case: dict[str, Any],
    evidence_items: list[dict[str, Any]],
    run_dir: Path,
    timeout_sec: int,
) -> dict[str, Any]:
    if shutil.which(codex_cmd) is None and not Path(codex_cmd).exists():
        raise CurationError(f"Codex CLI command not found: {codex_cmd}")

    prompt = build_codex_exec_prompt(case, evidence_items)
    with tempfile.TemporaryDirectory(prefix="curate_sv_codex_") as tmpdir:
        tmp = Path(tmpdir)
        schema_path = tmp / "decision_schema.json"
        output_path = tmp / "codex_result.json"
        schema_path.write_text(json.dumps(decision_json_schema()["schema"], indent=2) + "\n", encoding="utf-8")

        cmd = [
            codex_cmd,
            "exec",
            "--sandbox",
            "read-only",
            "--color",
            "never",
            "--skip-git-repo-check",
            "-C",
            str(run_dir),
            "-m",
            model,
            "--output-schema",
            str(schema_path),
            "-o",
            str(output_path),
        ]
        for item in evidence_items:
            cmd.extend(["-i", str(item["path"])])
        cmd.append("-")

        try:
            proc = subprocess.run(
                cmd,
                input=prompt,
                capture_output=True,
                text=True,
                timeout=timeout_sec,
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            raise CurationError(f"Codex CLI timed out after {timeout_sec}s") from exc
        except FileNotFoundError as exc:
            raise CurationError(f"Codex CLI command not found: {codex_cmd}") from exc

        if proc.returncode != 0:
            detail = proc.stderr.strip() or proc.stdout.strip() or f"exit={proc.returncode}"
            raise CurationError(f"Codex CLI failed: {detail}")
        if not output_path.exists():
            raise CurationError("Codex CLI did not produce an output file")

        try:
            result = json.loads(output_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise CurationError(f"Codex CLI returned invalid JSON: {exc}") from exc

    validate_decision_payload(result)
    return result


def dry_run_decision(case: dict[str, Any]) -> dict[str, Any]:
    unique_to = str(case["input"].get("unique_to", "")).strip().lower()
    if unique_to == "comparison":
        decision = "benchmark_correct"
    elif unique_to == "benchmark":
        decision = "comparison_correct"
    else:
        decision = "unsure"

    return {
        "decision": decision,
        "rationale_text": "Dry-run heuristic decision based on unique_to label. Replace by model-backed output in production runs.",
        "evidence_summary": "Labeled ref/mat/pat snapshot bundle was provided to the curation engine.",
        "confidence_note": "dry-run",
    }


def cmd_curate(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)

    if not cases:
        raise CurationError("Run has no cases")

    api_key = os.getenv(args.api_key_env)
    api_base = os.getenv("OPENAI_API_BASE", "https://api.openai.com/v1")

    if args.backend == "openai" and not args.dry_run and not api_key:
        raise CurationError(f"Environment variable {args.api_key_env} is required unless --dry-run is used")

    system_prompt = get_system_prompt()
    render_summary = run_doc.get("state", {}).get("render", {}).get("summary", {}) or {}
    blueprint_by_artifact = render_summary.get("artifact_blueprints", {}) or {}
    blueprint_by_tech = render_summary.get("manifest_blueprints", {}) or {}
    prompt_version = "v2-labeled-evidence" if args.backend == "openai" else "v2-labeled-evidence-codex-cli"
    started_at = iso_now()
    attempted_this_run = 0
    skipped_complete = 0
    stopped_reason: str | None = None

    curate_state = persist_curate_checkpoint(
        run_dir,
        run_doc,
        cases,
        status="running",
        backend=args.backend,
        prompt_version=prompt_version,
        model=args.model,
        force=args.force,
        blueprint_by_artifact=blueprint_by_artifact,
        blueprint_by_tech=blueprint_by_tech,
        started_at=started_at,
        max_cases=args.max_cases,
        attempted_this_run=attempted_this_run,
        skipped_complete=skipped_complete,
        stopped_reason=stopped_reason,
    )

    try:
        for case in cases:
            if case["curation"]["status"] == "complete" and not args.force:
                skipped_complete += 1
                curate_state = persist_curate_checkpoint(
                    run_dir,
                    run_doc,
                    cases,
                    status="running",
                    backend=args.backend,
                    prompt_version=prompt_version,
                    model=args.model,
                    force=args.force,
                    blueprint_by_artifact=blueprint_by_artifact,
                    blueprint_by_tech=blueprint_by_tech,
                    started_at=started_at,
                    max_cases=args.max_cases,
                    attempted_this_run=attempted_this_run,
                    skipped_complete=skipped_complete,
                    stopped_reason=stopped_reason,
                )
                continue

            required_items, optional_items, missing = collect_case_evidence(
                case, blueprint_by_artifact, blueprint_by_tech
            )
            evidence_items = required_items + optional_items

            if missing:
                set_case_curation_state(
                    case,
                    CURATION_STATUS_SKIPPED,
                    error="Skipped curation due to missing required artifacts: " + ", ".join(missing),
                    result=None,
                )
                curate_state = persist_curate_checkpoint(
                    run_dir,
                    run_doc,
                    cases,
                    status="running",
                    backend=args.backend,
                    prompt_version=prompt_version,
                    model=args.model,
                    force=args.force,
                    blueprint_by_artifact=blueprint_by_artifact,
                    blueprint_by_tech=blueprint_by_tech,
                    started_at=started_at,
                    max_cases=args.max_cases,
                    attempted_this_run=attempted_this_run,
                    skipped_complete=skipped_complete,
                    stopped_reason=stopped_reason,
                )
                continue

            if args.max_cases and attempted_this_run >= args.max_cases:
                stopped_reason = "max_cases"
                break

            attempted_this_run += 1
            try:
                if args.dry_run:
                    result = dry_run_decision(case)
                elif args.backend == "codex-cli":
                    result = call_codex_cli(
                        codex_cmd=args.codex_cmd,
                        model=args.model,
                        case=case,
                        evidence_items=evidence_items,
                        run_dir=run_dir,
                        timeout_sec=args.timeout_sec,
                    )
                else:
                    result = call_openai_chat(
                        api_key=api_key or "",
                        model=args.model,
                        system_prompt=system_prompt,
                        user_text=build_case_user_text(case, evidence_items),
                        evidence_items=evidence_items,
                        timeout_sec=args.timeout_sec,
                        api_base=api_base,
                    )

                set_case_curation_state(
                    case,
                    "complete",
                    error=None,
                    result=build_case_curation_result(
                        case, result, args.model, evidence_items, backend=args.backend, prompt_version=prompt_version
                    ),
                )
            except Exception as exc:  # noqa: BLE001
                set_case_curation_state(case, "failed", error=str(exc), result=None)

            curate_state = persist_curate_checkpoint(
                run_dir,
                run_doc,
                cases,
                status="running",
                backend=args.backend,
                prompt_version=prompt_version,
                model=args.model,
                force=args.force,
                blueprint_by_artifact=blueprint_by_artifact,
                blueprint_by_tech=blueprint_by_tech,
                started_at=started_at,
                max_cases=args.max_cases,
                attempted_this_run=attempted_this_run,
                skipped_complete=skipped_complete,
                stopped_reason=stopped_reason,
            )
    except KeyboardInterrupt:
        curate_state = persist_curate_checkpoint(
            run_dir,
            run_doc,
            cases,
            status="partial",
            backend=args.backend,
            prompt_version=prompt_version,
            model=args.model,
            force=args.force,
            blueprint_by_artifact=blueprint_by_artifact,
            blueprint_by_tech=blueprint_by_tech,
            started_at=started_at,
            max_cases=args.max_cases,
            attempted_this_run=attempted_this_run,
            skipped_complete=skipped_complete,
            stopped_reason="interrupted",
            completed_at=iso_now(),
        )
        print(json.dumps(curate_state, indent=2))
        return 1

    curate_state = finalize_curate_checkpoint(
        run_dir,
        run_doc,
        cases,
        backend=args.backend,
        prompt_version=prompt_version,
        model=args.model,
        force=args.force,
        blueprint_by_artifact=blueprint_by_artifact,
        blueprint_by_tech=blueprint_by_tech,
        started_at=started_at,
        max_cases=args.max_cases,
        attempted_this_run=attempted_this_run,
        skipped_complete=skipped_complete,
        stopped_reason=stopped_reason,
    )
    print(json.dumps(curate_state, indent=2))
    return 0


def build_image_item_for_batch(
    evidence_item: dict[str, Any], run_dir: Path, mode: str, image_url_prefix: str | None
) -> dict[str, Any]:
    path = Path(str(evidence_item["path"]))
    if mode == "data-url":
        return {"type": "image_url", "image_url": {"url": _encode_image_data_url(path)}}

    if mode == "url":
        if not image_url_prefix:
            raise CurationError("--image-url-prefix is required when --image-mode=url")
        rel = path.resolve().relative_to(run_dir.resolve())
        url = image_url_prefix.rstrip("/") + "/" + str(rel).replace(os.sep, "/")
        return {"type": "image_url", "image_url": {"url": url}}

    raise CurationError(f"Unsupported image mode: {mode}")


def cmd_curate_batch(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)
    paths = run_paths(run_dir)
    ensure_dir(paths["batch_requests_dir"])
    ensure_dir(paths["batch_results_dir"])

    system_prompt = get_system_prompt()
    render_summary = run_doc.get("state", {}).get("render", {}).get("summary", {}) or {}
    blueprint_by_artifact = render_summary.get("artifact_blueprints", {}) or {}
    blueprint_by_tech = render_summary.get("manifest_blueprints", {}) or {}
    prompt_version = "v2-labeled-evidence-batch"
    request_ts = batch_timestamp()
    request_file = paths["batch_requests_dir"] / f"{args.run_id}_requests_{request_ts}.jsonl"
    latest_file = paths["batch_requests_dir"] / "latest_requests.jsonl"

    request_count = 0
    skipped_complete = 0
    skipped_missing = 0

    for case in cases:
        if case["curation"]["status"] == "complete" and not args.force:
            skipped_complete += 1
            continue

        required_items, optional_items, missing = collect_case_evidence(
            case, blueprint_by_artifact, blueprint_by_tech
        )
        evidence_items = required_items + optional_items
        if missing:
            skipped_missing += 1
            set_case_curation_state(
                case,
                CURATION_STATUS_SKIPPED,
                error="Skipped batch curation due to missing required artifacts: " + ", ".join(missing),
                result=None,
            )
            continue

        image_items = build_evidence_content_items(
            evidence_items,
            lambda item: build_image_item_for_batch(item, run_dir, args.image_mode, args.image_url_prefix),
        )

        payload = build_chat_completion_payload(
            model=args.model,
            system_prompt=system_prompt,
            user_text=build_case_user_text(case, evidence_items),
            content_items=image_items,
        )
        request_row = {
            "custom_id": case["case_id"],
            "method": "POST",
            "url": "/v1/chat/completions",
            "body": payload,
        }
        append_jsonl(request_file, request_row)
        request_count += 1

        if args.max_cases and request_count >= args.max_cases:
            break

    if request_count == 0:
        raise CurationError("No eligible cases were added to batch request file")

    shutil.copy2(request_file, latest_file)
    save_cases(run_dir, cases)

    batch_state: dict[str, Any] = {
        "status": "prepared",
        "prepared_at": iso_now(),
        "request_file": str(request_file),
        "latest_request_file": str(latest_file),
        "request_count": request_count,
        "skipped_complete": skipped_complete,
        "skipped_missing_artifacts": skipped_missing,
        "image_mode": args.image_mode,
        "model": args.model,
        "prompt_version": prompt_version,
    }

    api_base = os.getenv("OPENAI_API_BASE", "https://api.openai.com/v1")
    if args.submit:
        api_key = os.getenv(args.api_key_env)
        if not api_key:
            raise CurationError(f"Environment variable {args.api_key_env} is required with --submit")

        upload = openai_upload_batch_file(api_key, api_base, request_file, args.timeout_sec)
        input_file_id = str(upload.get("id", "")).strip()
        if not input_file_id:
            raise CurationError("OpenAI file upload did not return id")

        batch_payload = {
            "input_file_id": input_file_id,
            "endpoint": "/v1/chat/completions",
            "completion_window": args.completion_window,
            "metadata": {
                "run_id": args.run_id,
                "request_file": request_file.name,
                "tool": "sv-curation-cli",
            },
        }
        batch_create = openai_json_request(api_key, api_base, "/batches", batch_payload, args.timeout_sec)
        batch_id = str(batch_create.get("id", "")).strip()
        if not batch_id:
            raise CurationError("OpenAI batch create did not return id")

        batch_state["status"] = "submitted"
        batch_state["submitted_at"] = iso_now()
        batch_state["batch_id"] = batch_id
        batch_state["input_file_id"] = input_file_id
        batch_state["batch_response"] = batch_create

    run_doc["updated_at"] = iso_now()
    run_doc["state"]["curate_batch"] = batch_state
    save_run(run_dir, run_doc)
    print(json.dumps(batch_state, indent=2))
    return 0


def cmd_ingest_batch_results(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)
    paths = run_paths(run_dir)
    ensure_dir(paths["batch_results_dir"])

    api_base = os.getenv("OPENAI_API_BASE", "https://api.openai.com/v1")
    render_summary = run_doc.get("state", {}).get("render", {}).get("summary", {}) or {}
    blueprint_by_artifact = render_summary.get("artifact_blueprints", {}) or {}
    blueprint_by_tech = render_summary.get("manifest_blueprints", {}) or {}
    batch_prompt_version = str(run_doc.get("state", {}).get("curate_batch", {}).get("prompt_version", "v1-batch"))
    results_path: Path
    batch_info: dict[str, Any] | None = None
    batch_id = args.batch_id

    if args.results_jsonl:
        results_path = Path(args.results_jsonl).resolve()
        if not results_path.exists():
            raise CurationError(f"Batch results file not found: {results_path}")
    else:
        state_batch = run_doc.get("state", {}).get("curate_batch", {})
        if not batch_id:
            batch_id = state_batch.get("batch_id")
        if not batch_id:
            raise CurationError("No --batch-id provided and no batch_id found in run state")

        api_key = os.getenv(args.api_key_env)
        if not api_key:
            raise CurationError(f"Environment variable {args.api_key_env} is required when downloading results")

        batch_info = openai_get_request(api_key, api_base, f"/batches/{batch_id}", args.timeout_sec)
        output_file_id = batch_info.get("output_file_id")
        if not output_file_id:
            raise CurationError(
                f"Batch {batch_id} has no output_file_id yet (status={batch_info.get('status')}). Try again after completion."
            )
        results_path = paths["batch_results_dir"] / f"{batch_id}_output.jsonl"
        openai_download_file_content(api_key, api_base, output_file_id, results_path, args.timeout_sec)

        error_file_id = batch_info.get("error_file_id")
        if error_file_id:
            error_path = paths["batch_results_dir"] / f"{batch_id}_errors.jsonl"
            openai_download_file_content(api_key, api_base, error_file_id, error_path, args.timeout_sec)

    case_by_id = {case["case_id"]: case for case in cases}
    total_rows = 0
    applied = 0
    failed = 0
    skipped_unknown = 0
    skipped_complete = 0
    parse_errors = 0

    with results_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            total_rows += 1
            try:
                row = json.loads(line)
            except Exception:
                parse_errors += 1
                continue

            custom_id = row.get("custom_id")
            if not custom_id or custom_id not in case_by_id:
                skipped_unknown += 1
                continue

            case = case_by_id[custom_id]
            if case["curation"]["status"] == "complete" and not args.force:
                skipped_complete += 1
                continue

            try:
                required_items, optional_items, _ = collect_case_evidence(
                    case, blueprint_by_artifact, blueprint_by_tech
                )
                evidence_items = required_items + optional_items
                response = row.get("response")
                status_code = int(response.get("status_code", 0)) if response else 0
                if response and 200 <= status_code < 300:
                    body = response.get("body", {})
                    if isinstance(body, str):
                        body = json.loads(body)
                    result = _extract_openai_json(body)
                    model_name = str(body.get("model", "")).strip() or args.model_fallback
                    set_case_curation_state(
                        case,
                        "complete",
                        error=None,
                        result=build_case_curation_result(
                            case,
                            result,
                            model_name,
                            evidence_items,
                            backend="openai-batch",
                            prompt_version=batch_prompt_version,
                        ),
                    )
                    applied += 1
                else:
                    err = row.get("error")
                    err_text = json.dumps(err, ensure_ascii=False) if err else f"batch row failed: status={status_code}"
                    set_case_curation_state(case, "failed", error=err_text, result=None)
                    failed += 1
            except Exception as exc:  # noqa: BLE001
                set_case_curation_state(case, "failed", error=str(exc), result=None)
                failed += 1

    save_cases(run_dir, cases)
    counts = curation_status_counts(cases)

    run_doc["updated_at"] = iso_now()
    run_doc["state"]["curate"] = {
        "status": "complete" if counts["failed"] == 0 else "partial",
        "completed_at": iso_now(),
        "summary": {"total": len(cases), **counts},
    }
    run_doc["state"]["curate_batch"] = {
        **run_doc.get("state", {}).get("curate_batch", {}),
        "status": "ingested",
        "ingested_at": iso_now(),
        "last_results_file": str(results_path),
        "last_batch_id": batch_id,
        "last_batch_info": batch_info,
        "ingest_summary": {
            "total_rows": total_rows,
            "applied": applied,
            "failed": failed,
            "skipped_unknown": skipped_unknown,
            "skipped_complete": skipped_complete,
            "parse_errors": parse_errors,
        },
    }
    save_run(run_dir, run_doc)

    print(json.dumps(run_doc["state"]["curate_batch"]["ingest_summary"], indent=2))
    if args.strict and (failed > 0 or parse_errors > 0):
        return 1
    return 0


def export_rows(cases: list[dict[str, Any]], input_fields: list[str]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for case in sorted(cases, key=lambda item: item["row_index"]):
        row: dict[str, Any] = {field: case["input"].get(field, "") for field in input_fields}
        row["case_id"] = case["case_id"]
        row["ref_locus"] = case["loci"].get("ref")
        row["mat_locus"] = case["loci"].get("mat")
        row["pat_locus"] = case["loci"].get("pat")

        result = case["curation"].get("result")
        row["decision"] = result.get("decision") if result else ""
        row["rationale_text"] = result.get("rationale_text") if result else ""
        row["evidence_summary"] = result.get("evidence_summary") if result else ""
        row["confidence_note"] = result.get("confidence_note") if result else ""
        row["backend"] = result.get("backend") if result else ""
        row["model"] = result.get("model") if result else ""
        row["prompt_version"] = result.get("prompt_version") if result else ""
        row["curated_at"] = result.get("created_at") if result else ""

        row["ref_pacbio"] = case["evidence"]["artifacts"].get("ref_pacbio", "")
        row["mat_pacbio"] = case["evidence"]["artifacts"].get("mat_pacbio", "")
        row["pat_pacbio"] = case["evidence"]["artifacts"].get("pat_pacbio", "")
        row["ref_element_long"] = case["evidence"]["artifacts"].get("ref_element_long", "")
        row["mat_element_long"] = case["evidence"]["artifacts"].get("mat_element_long", "")
        row["pat_element_long"] = case["evidence"]["artifacts"].get("pat_element_long", "")
        row["element_missing"] = case["evidence"]["evidence_flags"].get("element_missing", False)
        row["render_status"] = case["evidence"]["render"].get("status", "")
        row["curation_status"] = case["curation"].get("status", "")
        row["curation_error"] = case["curation"].get("error", "") or ""
        rows.append(row)
    return rows


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def cmd_export(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)

    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)

    input_fields = run_doc.get("inputs", {}).get("fields", REQUIRED_COLUMNS)
    rows = export_rows(cases, input_fields)

    formats = [fmt.strip().lower() for fmt in args.formats.split(",") if fmt.strip()]
    written: dict[str, str] = {}

    if "tsv" in formats:
        tsv_path = outdir / f"{args.run_id}_curation.tsv"
        write_tsv(tsv_path, rows)
        written["tsv"] = str(tsv_path)

    if "jsonl" in formats:
        jsonl_path = outdir / f"{args.run_id}_curation.jsonl"
        write_jsonl(jsonl_path, rows)
        written["jsonl"] = str(jsonl_path)

    run_doc["updated_at"] = iso_now()
    run_doc["state"]["export"] = {
        "status": "complete",
        "completed_at": iso_now(),
        "files": written,
    }
    save_run(run_dir, run_doc)

    print(json.dumps({"ok": True, "files": written, "row_count": len(rows)}, indent=2))
    return 0


def build_audit(cases: list[dict[str, Any]]) -> dict[str, Any]:
    summary = {
        "total_cases": len(cases),
        "render_complete": 0,
        "render_partial": 0,
        "render_failed": 0,
        "curation_complete": 0,
        "curation_failed": 0,
        "curation_skipped": 0,
        "missing_required_artifacts": 0,
        "element_missing_cases": 0,
    }

    details = []

    for case in cases:
        render_status = case["evidence"]["render"].get("status", "pending")
        if render_status == "complete":
            summary["render_complete"] += 1
        elif render_status == "partial":
            summary["render_partial"] += 1
        elif render_status == "failed":
            summary["render_failed"] += 1

        curation_status = case["curation"].get("status", "pending")
        if curation_status == "complete":
            summary["curation_complete"] += 1
        elif curation_status == "failed":
            summary["curation_failed"] += 1
        elif curation_status == CURATION_STATUS_SKIPPED:
            summary["curation_skipped"] += 1

        missing = []
        for key in ["ref_pacbio", "mat_pacbio", "pat_pacbio"]:
            path = case["evidence"]["artifacts"].get(key)
            if not path or not Path(path).exists():
                missing.append(key)

        if missing:
            summary["missing_required_artifacts"] += 1

        if case["evidence"]["evidence_flags"].get("element_missing"):
            summary["element_missing_cases"] += 1

        if missing or curation_status in {"failed", CURATION_STATUS_SKIPPED}:
            details.append(
                {
                    "case_id": case["case_id"],
                    "missing_required": missing,
                    "render_errors": case["evidence"]["render"].get("errors", []),
                    "curation_status": curation_status,
                    "curation_error": case["curation"].get("error"),
                }
            )

    return {"summary": summary, "details": details}


def cmd_audit(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    _ = load_run(run_dir)
    cases = load_cases(run_dir)

    report = build_audit(cases)
    print(json.dumps(report, indent=2))

    if args.strict:
        issues = report["summary"]["missing_required_artifacts"] + report["summary"]["curation_failed"]
        if issues > 0:
            return 1
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="curate-sv", description="CLI-first SV curation workflow")
    parser.add_argument("--runs-dir", default="./sv_curation_runs", help="Directory to store run workspaces")

    subparsers = parser.add_subparsers(dest="command", required=True)

    p_import = subparsers.add_parser("import", help="Import discrepancy table and session XML files")
    p_import.add_argument("--sampled-tsv", required=True)
    p_import.add_argument("--ref-session", required=True)
    p_import.add_argument("--mat-session", required=True)
    p_import.add_argument("--pat-session", required=True)
    p_import.add_argument("--session-manifest", default=None, help="Optional YAML manifest describing derived session blueprints")
    p_import.add_argument("--comparison-vcf", default=None)
    p_import.add_argument("--comparison-vcf-index", default=None)
    p_import.add_argument("--run-id", required=True)
    p_import.add_argument("--force", action="store_true")
    p_import.add_argument(
        "--allow-unresolved-resource-paths",
        action="store_true",
        help="Allow sessions that reference BAM/CRAM paths which are neither streamable URLs nor existing local files",
    )
    p_import.set_defaults(func=cmd_import)

    p_render = subparsers.add_parser("render", help="Render snapshot artifacts via IGV batch scripts")
    p_render.add_argument("--run-id", required=True)
    p_render.add_argument("--profile", default=PROFILE_PACBIO_CORE)
    p_render.add_argument(
        "--session-manifest",
        default=None,
        help="Optional YAML manifest override. If omitted, render uses the manifest copied at import time when present.",
    )
    p_render.add_argument("--include-element-long", action="store_true")
    p_render.add_argument("--workers", type=int, default=2)
    default_igv_cmd = os.getenv("CURATE_SV_IGV") or shutil.which("igv.sh") or shutil.which("igv") or "igv.sh"
    p_render.add_argument("--igv-cmd", default=default_igv_cmd)
    p_render.add_argument("--retries", type=int, default=1)
    p_render.add_argument("--timeout-sec", type=int, default=300)
    p_render.add_argument(
        "--igv-heap-gb",
        type=int,
        default=None,
        help="If set, run IGV with this Java heap size in GB via a temporary ~/.igv/java_arguments file",
    )
    p_render.add_argument("--enable-tview-fallback", action="store_true", default=False)
    p_render.add_argument("--tview-reference", default=None, help="Reference FASTA for optional samtools tview fallback")
    p_render.add_argument(
        "--tech-evidence-only",
        action="store_true",
        default=False,
        help="Render minimal tech-only sessions: keep one technology-specific coverage/alignment pair plus reference sequence",
    )
    p_render.add_argument("--force", action="store_true", help="Re-render even if snapshot files exist")
    p_render.set_defaults(func=cmd_render)

    p_curate = subparsers.add_parser("curate", help="Run AI curation decisions over rendered artifacts")
    p_curate.add_argument("--run-id", required=True)
    p_curate.add_argument("--model", required=True)
    p_curate.add_argument("--backend", choices=["openai", "codex-cli"], default="openai")
    p_curate.add_argument("--api-key-env", default="OPENAI_API_KEY")
    p_curate.add_argument("--codex-cmd", default="codex", help="Codex CLI command used when --backend=codex-cli")
    p_curate.add_argument("--timeout-sec", type=int, default=120)
    p_curate.add_argument("--max-cases", type=int, default=0)
    p_curate.add_argument("--dry-run", action="store_true", help="Skip API calls and generate deterministic placeholder decisions")
    p_curate.add_argument("--force", action="store_true")
    p_curate.set_defaults(func=cmd_curate)

    p_curate_batch = subparsers.add_parser("curate-batch", help="Prepare or submit OpenAI batch requests for curation")
    p_curate_batch.add_argument("--run-id", required=True)
    p_curate_batch.add_argument("--model", required=True)
    p_curate_batch.add_argument("--image-mode", choices=["data-url", "url"], default="data-url")
    p_curate_batch.add_argument("--image-url-prefix", default=None, help="Required when --image-mode=url")
    p_curate_batch.add_argument("--max-cases", type=int, default=0)
    p_curate_batch.add_argument("--submit", action="store_true", help="Upload request JSONL and create OpenAI batch job")
    p_curate_batch.add_argument("--completion-window", default="24h")
    p_curate_batch.add_argument("--api-key-env", default="OPENAI_API_KEY")
    p_curate_batch.add_argument("--timeout-sec", type=int, default=120)
    p_curate_batch.add_argument("--force", action="store_true")
    p_curate_batch.set_defaults(func=cmd_curate_batch)

    p_ingest_batch = subparsers.add_parser("ingest-batch-results", help="Ingest OpenAI batch outputs into case curation state")
    p_ingest_batch.add_argument("--run-id", required=True)
    p_ingest_batch.add_argument("--results-jsonl", default=None, help="Local batch output JSONL file. If omitted, download via OpenAI Batch API.")
    p_ingest_batch.add_argument("--batch-id", default=None)
    p_ingest_batch.add_argument("--api-key-env", default="OPENAI_API_KEY")
    p_ingest_batch.add_argument("--timeout-sec", type=int, default=120)
    p_ingest_batch.add_argument("--model-fallback", default="batch-model")
    p_ingest_batch.add_argument("--force", action="store_true")
    p_ingest_batch.add_argument("--strict", action="store_true")
    p_ingest_batch.set_defaults(func=cmd_ingest_batch_results)

    p_export = subparsers.add_parser("export", help="Export curation results to TSV/JSONL")
    p_export.add_argument("--run-id", required=True)
    p_export.add_argument("--outdir", required=True)
    p_export.add_argument("--formats", default="tsv,jsonl")
    p_export.set_defaults(func=cmd_export)

    p_audit = subparsers.add_parser("audit", help="Audit run completeness and errors")
    p_audit.add_argument("--run-id", required=True)
    p_audit.add_argument("--strict", action="store_true", help="Exit non-zero if required artifacts or curation failures exist")
    p_audit.set_defaults(func=cmd_audit)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        return int(args.func(args))
    except CurationError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


def main_cli() -> None:
    raise SystemExit(main())


if __name__ == "__main__":
    main_cli()
