#!/usr/bin/env python3
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import importlib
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
PROMPT_VERSION_OPENAI = "v4-assembly-aware-haplotype-guidance"
PROMPT_VERSION_CODEX_CLI = "v4-assembly-aware-haplotype-guidance-codex-cli"
PROMPT_VERSION_BATCH = "v4-assembly-aware-haplotype-guidance-batch"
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
PANEL_ASSESSMENT_FIELDS = {
    "ref": "ref_panel_assessment",
    "mat": "mat_panel_assessment",
    "pat": "pat_panel_assessment",
}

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
OPENAI_BACKGROUND_PENDING_STATUSES = {"queued", "in_progress"}
LOG_QUIET = False
LOG_VERBOSE = False


class CurationError(RuntimeError):
    pass


def configure_progress_logging(*, quiet: bool, verbose: bool) -> None:
    global LOG_QUIET, LOG_VERBOSE
    LOG_QUIET = quiet
    LOG_VERBOSE = verbose


def progress(message: str, *, verbose: bool = False) -> None:
    if LOG_QUIET:
        return
    if verbose and not LOG_VERBOSE:
        return
    timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
    print(f"[{timestamp}] {message}", file=sys.stderr, flush=True)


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


def normalize_float(value: str | None, default: float | None = None) -> float | None:
    if value is None:
        return default
    text = str(value).strip()
    if not text or text in {".", "NA", "nan", "NaN"}:
        return default
    try:
        return float(text)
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
    if status in {"complete", "failed", CURATION_STATUS_SKIPPED}:
        case["curation"]["response_status"] = None


def set_case_curation_running(
    case: dict[str, Any],
    *,
    response_id: str,
    response_status: str | None,
    backend: str,
) -> None:
    case["curation"]["status"] = "running"
    case["curation"]["updated_at"] = iso_now()
    case["curation"]["error"] = None
    case["curation"]["result"] = None
    case["curation"]["response_id"] = response_id
    case["curation"]["response_status"] = response_status
    case["curation"]["response_backend"] = backend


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
        "dashboard_dir": run_dir / "artifacts" / "dashboard",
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
            "response_id": None,
            "response_status": None,
            "response_backend": None,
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

    progress(
        f"import: starting run={run_id} sampled_tsv={sampled_tsv} "
        f"session_manifest={'yes' if session_manifest else 'no'} comparison_vcf={'yes' if comparison_vcf else 'no'}"
    )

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
            "evaluate": {"status": "pending", "completed_at": None},
            "dashboard": {"status": "pending", "completed_at": None},
            "export": {"status": "pending", "completed_at": None},
        },
    }
    save_run(run_dir, run_doc)

    progress(f"import: loaded {len(cases)} cases into run_dir={run_dir}")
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
                if view == "ref":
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

    progress(
        f"render: prepared {len(jobs)} IGV job(s) for {len(tasks)} snapshot(s) across {len(cases)} case(s) "
        f"(workers={max(1, args.workers)}, include_element_long={args.include_element_long}, force={args.force})"
    )
    if not jobs:
        progress("render: no new IGV jobs were required; existing snapshots will be reused")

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
                        "snapshots_present": present,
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
            "snapshots_present": sum(1 for path in expected_paths if path.exists()),
            "stdout": stdout,
            "stderr": stderr,
        }

    case_by_id = {case["case_id"]: case for case in cases}

    if jobs:
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as executor:
            futures = [executor.submit(run_job, job) for job in jobs]
            completed_jobs = 0
            for future in as_completed(futures):
                result = future.result()
                job: RenderBatchJob = result["job"]
                completed_jobs += 1
                status_label = "ok" if result["ok"] else "failed"
                progress(
                    f"render: job {completed_jobs}/{len(jobs)} {job.view}/{job.tech} {status_label} "
                    f"after {result['attempts']} attempt(s); snapshots={result['snapshots_present']}/{len(job.tasks)}"
                )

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
                        progress(
                            f"render: fallback {task.case_id} {task.snapshot_key} -> {fallback_info['message']}",
                            verbose=True,
                        )

                    render["errors"].append(
                        f"{task.snapshot_key}: {result['error']}"
                    )
                    if fallback_info:
                        render["errors"].append(
                            f"{task.snapshot_key} fallback: {fallback_info['message']}"
                        )

    for case in cases:
        render = case["evidence"]["render"]
        missing_required = missing_required_artifacts_for_case(case)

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
    partial = sum(1 for case in cases if case["evidence"]["render"]["status"] == "partial")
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

    progress(
        f"render: completed run={args.run_id} complete={complete} partial={partial} failed={failed} tasks={len(tasks)}"
    )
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
                "ref_panel_assessment": {"type": "string", "minLength": 12},
                "mat_panel_assessment": {"type": "string", "minLength": 12},
                "pat_panel_assessment": {"type": "string", "minLength": 12},
                "rationale_text": {"type": "string", "minLength": 20},
                "evidence_summary": {"type": "string", "minLength": 10},
                "confidence_note": {"type": "string", "minLength": 3},
            },
            "required": [
                "decision",
                "ref_panel_assessment",
                "mat_panel_assessment",
                "pat_panel_assessment",
                "rationale_text",
                "evidence_summary",
                "confidence_note",
            ],
            "additionalProperties": False,
        },
    }


def parse_info_field(info: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for token in str(info or "").split(";"):
        token = token.strip()
        if not token:
            continue
        if "=" in token:
            key, value = token.split("=", 1)
            key = key.strip()
            if key:
                parsed[key] = value.strip()
        else:
            parsed[token] = "true"
    return parsed


def short_text(value: str | None, limit: int = 80) -> str:
    text = str(value or "").strip()
    if len(text) <= limit:
        return text
    return text[: max(0, limit - 3)].rstrip() + "..."


def discrepancy_direction_label(unique_to: str) -> str:
    value = str(unique_to or "").strip().lower()
    if value == "benchmark":
        return "benchmark-only call"
    if value == "comparison":
        return "comparison-only call"
    return value or "unknown discrepancy direction"


def artifact_required_for_case(case: dict[str, Any], spec: dict[str, Any]) -> bool:
    if not spec.get("required"):
        return False
    view = str(spec.get("view", "")).strip()
    if view == "ref":
        return True
    return bool(case.get("loci", {}).get(view))


def missing_required_artifacts_for_case(case: dict[str, Any]) -> list[str]:
    missing: list[str] = []
    for spec in ARTIFACT_SPECS:
        if not artifact_required_for_case(case, spec):
            continue
        artifact_key = str(spec["artifact_key"])
        path = case["evidence"]["artifacts"].get(artifact_key)
        if not path or not Path(path).exists():
            missing.append(artifact_key)
    return missing


def build_unavailable_haplotype_panels(case: dict[str, Any]) -> list[dict[str, Any]]:
    input_row = case.get("input", {})
    ref_chrom = str(input_row.get("GRCh38_chr") or input_row.get("CHROM") or "").strip().lower()
    sex_chrom_context = ref_chrom in {"x", "y", "chrx", "chry"}
    panels: list[dict[str, Any]] = []
    for view in ["mat", "pat"]:
        if case.get("loci", {}).get(view):
            continue
        note = (
            f"No {VIEW_LABELS[view].lower()} assembly-space coordinates were provided in the input TSV. "
            "Treat this as unavailable evidence, not as evidence against the event."
        )
        if sex_chrom_context:
            note += " This can be expected for sex-chromosome loci."
        else:
            note += " This can happen for sex-chromosome or unresolved-haplotype loci."
        panels.append(
            {
                "view": view,
                "view_label": VIEW_LABELS[view],
                "reason": note,
            }
        )
    return panels


def build_panel_interpretation_guide(case: dict[str, Any]) -> dict[str, str]:
    guide = {
        "ref_panel": (
            "Use the ref panel to inspect read support and context at the reference-space locus."
        ),
        "assembly_haplotype_panels": (
            "In mat and pat assembly-space panels, clean read alignments support the assembly haplotype itself and, "
            "when consistent with the labeled context tracks, can support the benchmark call for that haplotype."
        ),
    }
    if build_unavailable_haplotype_panels(case):
        guide["unavailable_haplotype_panels"] = (
            "If a mat or pat panel is unavailable because no coordinates were provided, mention that explicitly and do not "
            "treat the missing panel as negative evidence."
        )
    return guide


def default_panel_assessment_text(case: dict[str, Any], view: str) -> str:
    view_label = VIEW_LABELS[view]
    locus = case.get("loci", {}).get(view)
    if not locus:
        if view == "ref":
            return "No reference-space coordinates were provided, so the ref panel is unavailable in this run."
        return (
            f"No {view_label.lower()} assembly-space coordinates were provided, so the {view} panel is unavailable in this run."
        )
    if view == "ref":
        return "Reference panel assessment was not provided by this result payload."
    return f"{view_label} panel assessment was not provided by this result payload."


def normalize_decision_payload(case: dict[str, Any], result: dict[str, Any]) -> dict[str, Any]:
    normalized = dict(result)
    for view, field in PANEL_ASSESSMENT_FIELDS.items():
        text = str(normalized.get(field, "")).strip()
        normalized[field] = text or default_panel_assessment_text(case, view)
    return normalized


def build_case_context_summary(case: dict[str, Any], track_mode: str | None) -> dict[str, Any]:
    info = case["input"]
    parsed_info = parse_info_field(info.get("INFO", ""))
    sv_size_bp = normalize_int(info.get("SVLEN"))
    repeat_context: dict[str, Any] = {
        "tandem_repeat_annotation": info.get("TR_anno", ""),
        "has_trf_annotation": "TRF" in parsed_info,
    }
    if parsed_info.get("TRFperiod"):
        repeat_context["trf_period_bp"] = normalize_int(parsed_info.get("TRFperiod"))
    if parsed_info.get("TRFcopies"):
        repeat_context["trf_copies"] = normalize_float(parsed_info.get("TRFcopies"))
    if parsed_info.get("TRFrepeat"):
        repeat_context["trf_repeat_motif"] = short_text(parsed_info.get("TRFrepeat"), limit=48)

    difficulty_flags: list[str] = []
    tr_anno = str(info.get("TR_anno", "")).strip().lower()
    if tr_anno and tr_anno != "nontr":
        difficulty_flags.append("tandem_repeat_locus")
    lcr = normalize_float(parsed_info.get("LCR"))
    if lcr is not None and lcr >= 0.9:
        difficulty_flags.append("high_low_complexity_content")
    remap = str(parsed_info.get("REMAP", "")).strip().lower()
    if remap and remap not in {"none", "na"}:
        difficulty_flags.append(f"remap_context:{remap}")
    if "TRF" in parsed_info:
        difficulty_flags.append("trf_overlap")

    return {
        "discrepancy_direction": discrepancy_direction_label(info.get("unique_to", "")),
        "sv_type": info.get("SVTYPE", ""),
        "sv_size_bp": abs(sv_size_bp) if sv_size_bp is not None else None,
        "sv_category": info.get("sv_cat", ""),
        "repeat_context": repeat_context,
        "difficulty_flags": difficulty_flags,
        "selected_info_fields": {
            key: parsed_info[key]
            for key in ["LCR", "REMAP", "StartDistance", "TRFdiff", "TRFperiod", "TRFcopies"]
            if key in parsed_info
        },
        "track_mode": track_mode or "full",
    }


def build_analysis_checklist(case: dict[str, Any], track_mode: str | None) -> list[str]:
    info = case["input"]
    parsed_info = parse_info_field(info.get("INFO", ""))
    lcr = normalize_float(parsed_info.get("LCR"))
    remap = str(parsed_info.get("REMAP", "")).strip().lower()
    unavailable_haplotype_panels = build_unavailable_haplotype_panels(case)
    checklist = [
        "Assess the ref, mat, and pat panels separately before making a final decision, and state what each panel supports or fails to support.",
        "Use haplotype-resolved evidence explicitly: support on only one of mat or pat can still support a real heterozygous event; support on both haplotypes is evidence for a shared or homozygous event; support on neither haplotype weakens the call.",
        "For mat and pat assembly-space panels, clean read alignments support the assembly haplotype itself. In those panels, use labeled variant/context tracks, or the absence of a variant in a clean panel, to decide whether that haplotype differs from reference or looks reference-like.",
        "Treat the decision as benchmark_correct when the benchmark-only explanation fits the combined evidence better than the comparison-only explanation, and comparison_correct when the opposite is true.",
        "If the visible evidence is noisy, contradictory, or too weak to distinguish the two explanations, choose unsure.",
    ]
    if unavailable_haplotype_panels:
        checklist.append(
            "If a maternal or paternal panel is unavailable because no coordinates were provided, say that explicitly and base the decision on the remaining panels. Do not treat an unavailable haplotype panel as evidence against the event."
        )

    tr_anno = str(info.get("TR_anno", "")).strip().lower()
    if tr_anno and tr_anno != "nontr" or "TRF" in parsed_info:
        checklist.append(
            "This locus has repeat context. Small breakpoint shifts inside the repeat can still represent the same underlying event, so focus on event presence, approximate size, haplotype consistency, and whether the assembly-supported panel carries the event rather than exact breakpoint placement."
        )

    if (remap and remap not in {"none", "na"}) or (lcr is not None and lcr >= 0.9):
        checklist.append(
            "This locus may be prone to alignment ambiguity or low-complexity artifacts. Distinguish broad, consistent read support from isolated noisy reads or unstable split-read placement."
        )

    if track_mode == "tech_evidence_only":
        checklist.append(
            "This run used tech_evidence_only snapshots. Do not infer biological absence from missing context tracks; rely on the alignments, coverage, reference sequence, and any text summaries that were provided."
        )
    else:
        checklist.append("Use context tracks when they are visible, especially repeat or benchmark annotations that explain why the locus is difficult.")

    return checklist


def get_system_prompt() -> str:
    return (
        "You are curating structural variant discrepancies. "
        "Given SV metadata and sequencing evidence images, choose exactly one decision: "
        "benchmark_correct, comparison_correct, or unsure. "
        "Each evidence image is preceded by a text label describing view, technology, locus, artifact key, and blueprint. "
        "Use those labels explicitly instead of relying on image order alone. "
        "Compare ref, mat, and pat evidence separately, then reconcile them into a single decision. "
        "Explicitly reason about whether the event is supported on neither, one, or both haplotypes. "
        "In mat and pat assembly-space panels, clean read alignments support the assembly haplotype itself. Use labeled variant or context tracks, or their absence in a clean panel, to decide whether that haplotype differs from reference or looks reference-like. "
        "If a maternal or paternal locus is missing from the input, that panel is unavailable evidence rather than evidence against the event. "
        "Return separate ref_panel_assessment, mat_panel_assessment, and pat_panel_assessment fields. Each one should be a concise, panel-specific statement, and unavailable panels should be called out explicitly. "
        "In repeat-heavy or low-complexity loci, tolerate breakpoint wobble if the same underlying event is still supported. "
        "Prefer unsure when the evidence could be explained by sequencing or alignment artifacts. "
        "The rationale_text should mention ref, mat, and pat, including explicitly noting any unavailable haplotype panel. "
        "The evidence_summary should name the decisive panels or explain why no panel was decisive."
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
            "required": artifact_required_for_case(case, spec),
            "blueprint_id": blueprint_id,
            "path": str(Path(path)) if path else None,
        }

        if not path or not Path(path).exists():
            if evidence_item["required"]:
                missing.append(artifact_key)
            continue

        if evidence_item["required"]:
            required_items.append(evidence_item)
        else:
            optional_items.append(evidence_item)

    return required_items, optional_items, missing


def build_case_user_text(
    case: dict[str, Any],
    evidence_items: list[dict[str, Any]],
    track_mode: str | None = None,
) -> str:
    unavailable_haplotype_panels = build_unavailable_haplotype_panels(case)
    payload = {
        "case_id": case["case_id"],
        "case_summary": build_case_context_summary(case, track_mode),
        "loci": case["loci"],
        "input": case["input"],
        "panel_interpretation_guide": build_panel_interpretation_guide(case),
        "unavailable_haplotype_panels": unavailable_haplotype_panels,
        "expected_output_fields": {
            "ref_panel_assessment": "One concise statement describing what the ref panel supports or fails to support.",
            "mat_panel_assessment": "One concise statement describing what the maternal assembly-space panel supports, or that it is unavailable.",
            "pat_panel_assessment": "One concise statement describing what the paternal assembly-space panel supports, or that it is unavailable.",
            "rationale_text": "A synthesis that reconciles ref, mat, and pat into a final decision.",
        },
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
        "analysis_checklist": build_analysis_checklist(case, track_mode),
        "instructions": (
            "Assess whether sequencing evidence supports the benchmark callset or comparison callset for this discrepancy. "
            "Use the labeled evidence panels explicitly, compare ref/mat/pat separately, and ground the decision in visible alignment evidence plus contextual tracks. "
            "For mat and pat assembly-space panels, treat clean read alignments as support for the assembly haplotype, then use the variant/context tracks or their absence to judge whether that haplotype carries a non-reference event. "
            "If a haplotype panel is unavailable because the TSV did not provide coordinates, note that explicitly and do not collapse it into a generic negative-evidence statement. "
            "Do not rely on image ordering alone, and do not collapse the haplotype-resolved views into a single generic statement."
        ),
    }
    return json.dumps(payload, ensure_ascii=False)


def build_evidence_label_text(item: dict[str, Any]) -> str:
    parts = [
        f"Evidence image: artifact_key={item['artifact_key']}",
        f"view={item['view']}",
        f"technology={item['technology_label']}",
        f"locus={item['locus'] or 'unknown'}",
        "panel_semantics=assembly_haplotype" if item["view"] in {"mat", "pat"} else "panel_semantics=reference_space",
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
    panel_assessments = [str(result.get(field, "")).strip() for field in PANEL_ASSESSMENT_FIELDS.values()]
    if decision not in DECISIONS:
        raise CurationError(f"Invalid decision from model: {decision}")
    if not rationale:
        raise CurationError("Model returned empty rationale_text")
    if not all(panel_assessments):
        raise CurationError("Model returned empty panel assessment text")


def build_case_curation_result(
    case: dict[str, Any],
    result: dict[str, Any],
    model: str,
    evidence_items: list[dict[str, Any]],
    backend: str = "openai",
    prompt_version: str = "v1",
    response_id: str | None = None,
) -> dict[str, Any]:
    result = normalize_decision_payload(case, result)
    validate_decision_payload(result)
    payload = {
        "decision": result.get("decision"),
        "ref_panel_assessment": str(result.get("ref_panel_assessment", "")).strip(),
        "mat_panel_assessment": str(result.get("mat_panel_assessment", "")).strip(),
        "pat_panel_assessment": str(result.get("pat_panel_assessment", "")).strip(),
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
        "unavailable_haplotype_panels": build_unavailable_haplotype_panels(case),
        "backend": backend,
        "model": model,
        "prompt_version": prompt_version,
        "created_at": iso_now(),
    }
    if response_id:
        payload["response_id"] = response_id
    return payload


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


def build_responses_text_config() -> dict[str, Any]:
    return {
        "format": {
            "type": "json_schema",
            **decision_json_schema(),
        }
    }


def build_responses_input(system_prompt: str, user_text: str, evidence_items: list[dict[str, Any]]) -> list[dict[str, Any]]:
    user_content: list[dict[str, Any]] = [{"type": "input_text", "text": user_text}]
    for item in evidence_items:
        user_content.append({"type": "input_text", "text": build_evidence_label_text(item)})
        user_content.append(
            {
                "type": "input_image",
                "image_url": _encode_image_data_url(Path(str(item["path"]))),
            }
        )

    return [
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": user_content},
    ]


def build_openai_client(api_key: str, api_base: str, timeout_sec: int) -> Any:
    try:
        openai_mod = importlib.import_module("openai")
    except ImportError as exc:
        raise CurationError(
            "The openai Python package is required for --backend=openai. Install project dependencies first."
        ) from exc

    client_kwargs: dict[str, Any] = {
        "api_key": api_key,
        "timeout": timeout_sec,
        "max_retries": 2,
    }
    if api_base:
        client_kwargs["base_url"] = api_base
    return openai_mod.OpenAI(**client_kwargs)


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


def parse_openai_response_text(response: Any) -> dict[str, Any]:
    output_text = str(getattr(response, "output_text", "") or "").strip()
    if output_text:
        return json.loads(output_text)

    model_dump = getattr(response, "model_dump", None)
    if callable(model_dump):
        return _extract_openai_json(model_dump())

    raise CurationError("OpenAI response missing output_text")


def format_openai_response_error(response: Any) -> str:
    status = str(getattr(response, "status", "") or "").strip() or "unknown"
    error = getattr(response, "error", None)
    incomplete = getattr(response, "incomplete_details", None)
    details = []
    if error:
        details.append(json.dumps(error, ensure_ascii=False, default=str))
    if incomplete:
        details.append(json.dumps(incomplete, ensure_ascii=False, default=str))
    if details:
        return f"OpenAI response finished with status={status}: " + " | ".join(details)
    return f"OpenAI response finished with status={status}"


def poll_openai_response(client: Any, response: Any, poll_interval_sec: float, *, progress_label: str | None = None) -> Any:
    status = str(getattr(response, "status", "") or "").strip()
    response_id = str(getattr(response, "id", "") or "").strip()
    started = time.monotonic()
    last_progress = started
    poll_count = 0

    if progress_label:
        progress(
            f"{progress_label} waiting on OpenAI response_id={response_id} "
            f"(status={status}, poll_interval={poll_interval_sec:.1f}s)"
        )

    while status in OPENAI_BACKGROUND_PENDING_STATUSES:
        time.sleep(max(0.0, poll_interval_sec))
        response = client.responses.retrieve(str(getattr(response, "id")))
        poll_count += 1
        status = str(getattr(response, "status", "") or "").strip()
        now = time.monotonic()
        if progress_label and status in OPENAI_BACKGROUND_PENDING_STATUSES and now - last_progress >= 30.0:
            progress(
                f"{progress_label} still waiting on response_id={response_id} after {int(now - started)}s "
                f"(status={status}, polls={poll_count})",
                verbose=True,
            )
            last_progress = now

    if progress_label:
        progress(
            f"{progress_label} OpenAI response_id={response_id} reached status={status or 'unknown'} "
            f"after {int(time.monotonic() - started)}s"
        )
    return response


def create_openai_response(
    client: Any,
    model: str,
    system_prompt: str,
    user_text: str,
    evidence_items: list[dict[str, Any]],
    *,
    background: bool,
    existing_response_id: str | None = None,
) -> Any:
    if existing_response_id:
        return client.responses.retrieve(existing_response_id)
    payload = {
        "model": model,
        "input": build_responses_input(system_prompt, user_text, evidence_items),
        "text": build_responses_text_config(),
    }
    if background:
        payload["background"] = True
        payload["store"] = True
    return client.responses.create(**payload)


def finalize_openai_response(
    response: Any,
    client: Any,
    poll_interval_sec: float,
    *,
    progress_label: str | None = None,
) -> tuple[dict[str, Any], str]:
    response_id = str(getattr(response, "id", "") or "").strip()
    if not response_id:
        raise CurationError("OpenAI Responses API did not return a response id")

    if str(getattr(response, "status", "") or "").strip() in OPENAI_BACKGROUND_PENDING_STATUSES:
        response = poll_openai_response(client, response, poll_interval_sec, progress_label=progress_label)

    status = str(getattr(response, "status", "") or "").strip()
    if status and status != "completed":
        raise CurationError(format_openai_response_error(response))

    result = parse_openai_response_text(response)
    return result, response_id


def build_batch_chat_completion_payload(
    model: str,
    system_prompt: str,
    user_text: str,
    content_items: list[dict[str, Any]],
) -> dict[str, Any]:
    return build_chat_completion_payload(
        model=model,
        system_prompt=system_prompt,
        user_text=user_text,
        content_items=content_items,
    )


def build_codex_exec_prompt(
    case: dict[str, Any],
    evidence_items: list[dict[str, Any]],
    track_mode: str | None = None,
) -> str:
    lines = [
        get_system_prompt(),
        "",
        "Return only JSON that matches the provided schema.",
        "Do not run shell commands or modify files.",
        "",
        "Case payload:",
        build_case_user_text(case, evidence_items, track_mode=track_mode),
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
    track_mode: str | None,
    reasoning_effort: str | None,
    timeout_sec: int,
) -> dict[str, Any]:
    if shutil.which(codex_cmd) is None and not Path(codex_cmd).exists():
        raise CurationError(f"Codex CLI command not found: {codex_cmd}")

    prompt = build_codex_exec_prompt(case, evidence_items, track_mode=track_mode)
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
        ]
        if reasoning_effort:
            cmd.extend(["-c", f"model_reasoning_effort={json.dumps(reasoning_effort)}"])
        cmd.extend(
            [
                "--output-schema",
                str(schema_path),
                "-o",
                str(output_path),
            ]
        )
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

    return result


def dry_run_decision(case: dict[str, Any], evidence_items: list[dict[str, Any]]) -> dict[str, Any]:
    unique_to = str(case["input"].get("unique_to", "")).strip().lower()
    if unique_to == "comparison":
        decision = "benchmark_correct"
    elif unique_to == "benchmark":
        decision = "comparison_correct"
    else:
        decision = "unsure"
    available_artifacts = ", ".join(item["artifact_key"] for item in evidence_items) or "none"
    unavailable_haplotype_panels = build_unavailable_haplotype_panels(case)
    unavailable_note = ""
    if unavailable_haplotype_panels:
        unavailable_note = " Unavailable haplotype panels: " + ", ".join(
            panel["view"] for panel in unavailable_haplotype_panels
        ) + "."

    return {
        "decision": decision,
        "ref_panel_assessment": "Dry-run placeholder: the ref panel was available but not interpreted by a model.",
        "mat_panel_assessment": (
            "Dry-run placeholder: the maternal assembly-space panel was available but not interpreted by a model."
            if case.get("loci", {}).get("mat")
            else default_panel_assessment_text(case, "mat")
        ),
        "pat_panel_assessment": (
            "Dry-run placeholder: the paternal assembly-space panel was available but not interpreted by a model."
            if case.get("loci", {}).get("pat")
            else default_panel_assessment_text(case, "pat")
        ),
        "rationale_text": "Dry-run heuristic decision based on unique_to label. Replace by model-backed output in production runs.",
        "evidence_summary": f"Available labeled evidence panels: {available_artifacts}.{unavailable_note}",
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
    if args.background and args.backend != "openai" and not args.dry_run:
        raise CurationError("--background is only supported with --backend=openai")
    if args.poll_interval_sec < 0:
        raise CurationError("--poll-interval-sec must be >= 0")

    system_prompt = get_system_prompt()
    render_summary = run_doc.get("state", {}).get("render", {}).get("summary", {}) or {}
    blueprint_by_artifact = render_summary.get("artifact_blueprints", {}) or {}
    blueprint_by_tech = render_summary.get("manifest_blueprints", {}) or {}
    track_mode = render_summary.get("track_mode")
    prompt_version = PROMPT_VERSION_OPENAI if args.backend == "openai" else PROMPT_VERSION_CODEX_CLI
    started_at = iso_now()
    attempted_this_run = 0
    skipped_complete = 0
    stopped_reason: str | None = None
    eligible_before = count_curate_remaining_eligible_cases(
        cases,
        force=args.force,
        blueprint_by_artifact=blueprint_by_artifact,
        blueprint_by_tech=blueprint_by_tech,
    )
    openai_client = None
    if args.backend == "openai" and not args.dry_run:
        openai_client = build_openai_client(api_key=api_key or "", api_base=api_base, timeout_sec=args.timeout_sec)

    progress(
        f"curate: starting run={args.run_id} backend={args.backend} model={args.model} "
        f"eligible={eligible_before}/{len(cases)} max_cases={args.max_cases or 'all'} "
        f"background={bool(args.background)} dry_run={args.dry_run} force={args.force}"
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

    try:
        for case_index, case in enumerate(cases, start=1):
            case_id = case["case_id"]
            if case["curation"]["status"] == "complete" and not args.force:
                skipped_complete += 1
                progress(f"curate: case {case_index}/{len(cases)} {case_id} already complete; skipping", verbose=True)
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
                progress(f"curate: case {case_index}/{len(cases)} {case_id} skipped missing_artifacts={','.join(missing)}")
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
                progress(f"curate: stopping after {attempted_this_run} attempted case(s) due to --max-cases={args.max_cases}")
                break

            attempted_this_run += 1
            progress(
                f"curate: case {case_index}/{len(cases)} {case_id} starting "
                f"(attempt_in_run={attempted_this_run}, evidence_panels={len(evidence_items)})"
            )
            try:
                if args.dry_run:
                    result = dry_run_decision(case, evidence_items)
                    response_id = None
                elif args.backend == "codex-cli":
                    result = call_codex_cli(
                        codex_cmd=args.codex_cmd,
                        model=args.model,
                        case=case,
                        evidence_items=evidence_items,
                        run_dir=run_dir,
                        track_mode=track_mode,
                        reasoning_effort=args.codex_reasoning_effort,
                        timeout_sec=args.timeout_sec,
                    )
                    response_id = None
                else:
                    existing_response_id = str(case["curation"].get("response_id") or "").strip() or None
                    resume_background = bool(existing_response_id and case["curation"].get("status") == "running")
                    if resume_background:
                        progress(
                            f"curate: case {case_id} resuming stored OpenAI response_id={existing_response_id}",
                            verbose=True,
                        )
                    response = create_openai_response(
                        client=openai_client,
                        model=args.model,
                        system_prompt=system_prompt,
                        user_text=build_case_user_text(case, evidence_items, track_mode=track_mode),
                        evidence_items=evidence_items,
                        background=args.background or resume_background,
                        existing_response_id=existing_response_id if resume_background else None,
                    )
                    response_id = str(getattr(response, "id", "") or "").strip() or None
                    response_status = str(getattr(response, "status", "") or "").strip() or None
                    if response_id:
                        case["curation"]["response_id"] = response_id
                        case["curation"]["response_backend"] = "openai"
                    if response_status in OPENAI_BACKGROUND_PENDING_STATUSES:
                        set_case_curation_running(
                            case,
                            response_id=response_id or "",
                            response_status=response_status,
                            backend="openai",
                        )
                        progress(
                            f"curate: case {case_id} background response_id={response_id or 'n/a'} status={response_status}"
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
                    result, response_id = finalize_openai_response(
                        response=response,
                        client=openai_client,
                        poll_interval_sec=args.poll_interval_sec,
                        progress_label=f"curate: case {case_id}",
                    )

                set_case_curation_state(
                    case,
                    "complete",
                    error=None,
                    result=build_case_curation_result(
                        case,
                        result,
                        args.model,
                        evidence_items,
                        backend=args.backend,
                        prompt_version=prompt_version,
                        response_id=response_id,
                    ),
                )
                if response_id:
                    case["curation"]["response_id"] = response_id
                    case["curation"]["response_backend"] = args.backend
                progress(
                    f"curate: case {case_index}/{len(cases)} {case_id} complete decision={result.get('decision', 'n/a')}"
                )
            except Exception as exc:  # noqa: BLE001
                set_case_curation_state(case, "failed", error=str(exc), result=None)
                progress(f"curate: case {case_index}/{len(cases)} {case_id} failed error={short_text(str(exc), limit=160)}")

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
        progress("curate: interrupted by user; saving partial checkpoint")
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
    summary = curate_state["summary"]
    progress(
        f"curate: finished run={args.run_id} status={curate_state['status']} "
        f"complete={summary['complete']} failed={summary['failed']} skipped={summary['skipped']} "
        f"remaining_eligible={summary['remaining_eligible']}"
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
    track_mode = render_summary.get("track_mode")
    prompt_version = PROMPT_VERSION_BATCH
    request_ts = batch_timestamp()
    request_file = paths["batch_requests_dir"] / f"{args.run_id}_requests_{request_ts}.jsonl"
    latest_file = paths["batch_requests_dir"] / "latest_requests.jsonl"

    request_count = 0
    skipped_complete = 0
    skipped_missing = 0

    progress(
        f"curate-batch: starting run={args.run_id} model={args.model} submit={args.submit} "
        f"max_cases={args.max_cases or 'all'} image_mode={args.image_mode} force={args.force}"
    )

    for case_index, case in enumerate(cases, start=1):
        if case["curation"]["status"] == "complete" and not args.force:
            skipped_complete += 1
            progress(
                f"curate-batch: case {case_index}/{len(cases)} {case['case_id']} already complete; skipping",
                verbose=True,
            )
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
            progress(
                f"curate-batch: case {case_index}/{len(cases)} {case['case_id']} skipped missing_artifacts={','.join(missing)}"
            )
            continue

        image_items = build_evidence_content_items(
            evidence_items,
            lambda item: build_image_item_for_batch(item, run_dir, args.image_mode, args.image_url_prefix),
        )

        payload = build_batch_chat_completion_payload(
            model=args.model,
            system_prompt=system_prompt,
            user_text=build_case_user_text(case, evidence_items, track_mode=track_mode),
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
        if request_count == 1 or request_count % 25 == 0:
            progress(f"curate-batch: prepared {request_count} request(s) so far")

        if args.max_cases and request_count >= args.max_cases:
            progress(f"curate-batch: reached --max-cases={args.max_cases}; stopping request preparation")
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

        progress(f"curate-batch: uploading request file {request_file.name} to OpenAI Files API")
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
        progress(f"curate-batch: creating batch job from input_file_id={input_file_id}")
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
    progress(
        f"curate-batch: finished status={batch_state['status']} requests={request_count} "
        f"skipped_complete={skipped_complete} skipped_missing={skipped_missing}"
    )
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

    progress(
        f"ingest-batch-results: starting run={args.run_id} "
        f"source={'local file' if args.results_jsonl else 'OpenAI Batch API'} force={args.force}"
    )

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
        progress(
            f"ingest-batch-results: downloading output_file_id={output_file_id} for batch_id={batch_id} "
            f"to {results_path.name}"
        )
        openai_download_file_content(api_key, api_base, output_file_id, results_path, args.timeout_sec)

        error_file_id = batch_info.get("error_file_id")
        if error_file_id:
            error_path = paths["batch_results_dir"] / f"{batch_id}_errors.jsonl"
            progress(
                f"ingest-batch-results: downloading error_file_id={error_file_id} "
                f"to {error_path.name}",
                verbose=True,
            )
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

            if total_rows == 1 or total_rows % 100 == 0:
                progress(
                    f"ingest-batch-results: processed {total_rows} row(s) "
                    f"(applied={applied}, failed={failed}, parse_errors={parse_errors})"
                )

    save_cases(run_dir, cases)
    counts = curation_status_counts(cases)

    existing_batch_state = run_doc.get("state", {}).get("curate_batch", {}) or {}
    curate_started_at = (
        existing_batch_state.get("submitted_at")
        or existing_batch_state.get("prepared_at")
        or existing_batch_state.get("started_at")
        or iso_now()
    )
    curate_completed_at = iso_now()

    run_doc["updated_at"] = iso_now()
    run_doc["state"]["curate"] = {
        "status": "complete" if counts["failed"] == 0 else "partial",
        "started_at": curate_started_at,
        "updated_at": curate_completed_at,
        "completed_at": curate_completed_at,
        "backend": "openai-batch",
        "model": existing_batch_state.get("model") or args.model_fallback,
        "prompt_version": batch_prompt_version,
        "summary": {"total": len(cases), **counts},
    }
    run_doc["state"]["curate_batch"] = {
        **existing_batch_state,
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

    progress(
        f"ingest-batch-results: finished rows={total_rows} applied={applied} failed={failed} "
        f"skipped_unknown={skipped_unknown} skipped_complete={skipped_complete} parse_errors={parse_errors}"
    )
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
        row["ref_panel_assessment"] = result.get("ref_panel_assessment") if result else ""
        row["mat_panel_assessment"] = result.get("mat_panel_assessment") if result else ""
        row["pat_panel_assessment"] = result.get("pat_panel_assessment") if result else ""
        row["rationale_text"] = result.get("rationale_text") if result else ""
        row["evidence_summary"] = result.get("evidence_summary") if result else ""
        row["confidence_note"] = result.get("confidence_note") if result else ""
        row["backend"] = result.get("backend") if result else ""
        row["model"] = result.get("model") if result else ""
        row["prompt_version"] = result.get("prompt_version") if result else ""
        row["curated_at"] = result.get("created_at") if result else ""
        row["response_id"] = (
            result.get("response_id")
            if result and result.get("response_id")
            else case["curation"].get("response_id", "")
        )
        row["response_backend"] = case["curation"].get("response_backend", "")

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


def build_evaluation_report(
    run_doc: dict[str, Any],
    cases: list[dict[str, Any]],
    labels_by_case: dict[str, dict[str, Any]],
    labels_path: Path,
) -> dict[str, Any]:
    case_by_id = {case["case_id"]: case for case in cases}
    missing_case_ids_in_run: list[str] = []
    missing_predictions: list[dict[str, Any]] = []
    confusion: dict[str, int] = {}
    by_sv_type: dict[str, dict[str, Any]] = {}
    by_region_class: dict[str, dict[str, Any]] = {}

    scored_cases = 0
    correct = 0
    incorrect = 0
    predicted_unsure = 0

    for case_id, label in labels_by_case.items():
        case = case_by_id.get(case_id)
        if case is None:
            missing_case_ids_in_run.append(case_id)
            continue

        result = case["curation"].get("result")
        predicted = str((result or {}).get("decision", "")).strip()
        if case["curation"].get("status") != "complete" or predicted not in DECISIONS:
            missing_predictions.append(
                {
                    "case_id": case_id,
                    "curation_status": case["curation"].get("status"),
                    "curation_error": case["curation"].get("error"),
                }
            )
            continue

        expected = label["expected_decision"]
        scored_cases += 1
        if predicted == expected:
            correct += 1
        else:
            incorrect += 1
        if predicted == "unsure":
            predicted_unsure += 1

        confusion_key = f"{expected}->{predicted}"
        confusion[confusion_key] = confusion.get(confusion_key, 0) + 1

        sv_type = str(case["input"].get("SVTYPE", "")).strip() or "unknown"
        update_eval_bucket(by_sv_type.setdefault(sv_type, init_eval_bucket()), expected, predicted)

        region_class = "tandem_repeat_or_difficult" if case_is_tandem_repeat_or_difficult(case) else "other"
        update_eval_bucket(by_region_class.setdefault(region_class, init_eval_bucket()), expected, predicted)

    if scored_cases == 0:
        raise CurationError("No labeled completed cases were available to score")

    curate_state = run_doc.get("state", {}).get("curate", {}) or {}
    agreement_rate = correct / scored_cases
    return {
        "status": "complete",
        "completed_at": iso_now(),
        "labels_path": str(labels_path),
        "backend": curate_state.get("backend"),
        "model": curate_state.get("model"),
        "prompt_version": curate_state.get("prompt_version"),
        "summary": {
            "labeled_cases": len(labels_by_case),
            "scored_cases": scored_cases,
            "correct": correct,
            "incorrect": incorrect,
            "agreement_rate": agreement_rate,
            "predicted_unsure": predicted_unsure,
            "unsure_rate": predicted_unsure / scored_cases,
            "missing_case_ids_in_run": len(missing_case_ids_in_run),
            "missing_predictions": len(missing_predictions),
        },
        "by_sv_type": finalize_eval_buckets(by_sv_type),
        "by_region_class": finalize_eval_buckets(by_region_class),
        "confusion": dict(sorted(confusion.items())),
        "details": {
            "missing_case_ids_in_run": missing_case_ids_in_run,
            "missing_predictions": missing_predictions,
        },
    }


def cmd_export(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)

    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)
    progress(f"export: building outputs for run={args.run_id} outdir={outdir}")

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

    progress(f"export: wrote {len(written)} file(s) covering {len(rows)} row(s)")
    print(json.dumps({"ok": True, "files": written, "row_count": len(rows)}, indent=2))
    return 0


def load_expected_labels(path: Path) -> dict[str, dict[str, Any]]:
    suffix = path.suffix.lower()
    if suffix == ".jsonl":
        rows = read_jsonl(path)
    elif suffix == ".json":
        payload = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(payload, list):
            rows = payload
        elif isinstance(payload, dict) and isinstance(payload.get("labels"), list):
            rows = payload["labels"]
        else:
            raise CurationError(f"Unsupported JSON labels payload in {path}; expected a list or {{\"labels\": [...]}}")
    elif suffix in {".tsv", ".csv"}:
        delimiter = "\t" if suffix == ".tsv" else ","
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames is None:
                raise CurationError(f"Labels file is missing a header row: {path}")
            rows = [{k: (v if v is not None else "") for k, v in row.items()} for row in reader]
    else:
        raise CurationError(f"Unsupported labels file type: {path}. Use .jsonl, .json, .tsv, or .csv")

    labels_by_case: dict[str, dict[str, Any]] = {}
    for index, row in enumerate(rows, start=1):
        if not isinstance(row, dict):
            raise CurationError(f"Labels row {index} in {path} is not an object")
        case_id = str(row.get("case_id", "")).strip()
        if not case_id:
            raise CurationError(f"Labels row {index} in {path} is missing case_id")

        decision_key = next(
            (
                key
                for key in ["expected_decision", "expected_label", "label", "decision"]
                if str(row.get(key, "")).strip()
            ),
            None,
        )
        if decision_key is None:
            raise CurationError(
                f"Labels row {index} in {path} is missing expected_decision (or expected_label/label/decision)"
            )
        expected_decision = str(row.get(decision_key, "")).strip()
        if expected_decision not in DECISIONS:
            raise CurationError(f"Labels row {index} in {path} has invalid decision: {expected_decision}")
        if case_id in labels_by_case:
            raise CurationError(f"Duplicate case_id in labels file {path}: {case_id}")

        labels_by_case[case_id] = {
            "case_id": case_id,
            "expected_decision": expected_decision,
            "notes": str(row.get("notes", "")).strip(),
        }

    if not labels_by_case:
        raise CurationError(f"Labels file is empty: {path}")
    return labels_by_case


def case_is_tandem_repeat_or_difficult(case: dict[str, Any]) -> bool:
    parsed_info = parse_info_field(case["input"].get("INFO", ""))
    tr_anno = str(case["input"].get("TR_anno", "")).strip().lower()
    if tr_anno and tr_anno != "nontr":
        return True
    if "TRF" in parsed_info:
        return True
    lcr = normalize_float(parsed_info.get("LCR"))
    if lcr is not None and lcr >= 0.9:
        return True
    remap = str(parsed_info.get("REMAP", "")).strip().lower()
    return bool(remap and remap not in {"none", "na"})


def init_eval_bucket() -> dict[str, Any]:
    return {
        "total": 0,
        "correct": 0,
        "incorrect": 0,
        "predicted_unsure": 0,
    }


def update_eval_bucket(bucket: dict[str, Any], expected: str, predicted: str) -> None:
    bucket["total"] += 1
    if predicted == expected:
        bucket["correct"] += 1
    else:
        bucket["incorrect"] += 1
    if predicted == "unsure":
        bucket["predicted_unsure"] += 1


def finalize_eval_buckets(buckets: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    finalized: dict[str, dict[str, Any]] = {}
    for key, bucket in sorted(buckets.items()):
        total = bucket["total"]
        finalized[key] = {
            **bucket,
            "agreement_rate": (bucket["correct"] / total) if total else None,
            "unsure_rate": (bucket["predicted_unsure"] / total) if total else None,
        }
    return finalized


def cmd_evaluate(args: argparse.Namespace) -> int:
    if args.min_agreement is not None and not 0 <= args.min_agreement <= 1:
        raise CurationError("--min-agreement must be between 0 and 1")

    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)
    labels_path = Path(args.labels).resolve()
    if not labels_path.exists():
        raise CurationError(f"Labels file not found: {labels_path}")

    progress(f"evaluate: scoring run={args.run_id} against labels={labels_path}")

    labels_by_case = load_expected_labels(labels_path)
    report = build_evaluation_report(run_doc, cases, labels_by_case, labels_path)

    run_doc["updated_at"] = iso_now()
    run_doc.setdefault("state", {})["evaluate"] = report
    save_run(run_dir, run_doc)

    if args.out:
        out_path = Path(args.out).resolve()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        write_json(out_path, report)
        progress(f"evaluate: wrote report JSON to {out_path}", verbose=True)

    agreement_rate = report["summary"]["agreement_rate"]
    agreement_text = "n/a" if agreement_rate is None else f"{agreement_rate:.3f}"
    progress(
        f"evaluate: agreement={agreement_text} "
        f"correct={report['summary']['correct']} incorrect={report['summary']['incorrect']}"
    )
    print(json.dumps(report, indent=2))

    summary = report["summary"]
    if args.strict and (
        summary["incorrect"] > 0
        or summary["missing_case_ids_in_run"] > 0
        or summary["missing_predictions"] > 0
    ):
        return 1
    if args.min_agreement is not None and float(summary["agreement_rate"]) < args.min_agreement:
        return 1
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
        "cases_with_unavailable_haplotype_panels": 0,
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

        missing = missing_required_artifacts_for_case(case)

        if missing:
            summary["missing_required_artifacts"] += 1

        if case["evidence"]["evidence_flags"].get("element_missing"):
            summary["element_missing_cases"] += 1
        if build_unavailable_haplotype_panels(case):
            summary["cases_with_unavailable_haplotype_panels"] += 1

        if missing or curation_status in {"failed", CURATION_STATUS_SKIPPED}:
            details.append(
                {
                    "case_id": case["case_id"],
                    "missing_required": missing,
                    "unavailable_haplotype_panels": build_unavailable_haplotype_panels(case),
                    "render_errors": case["evidence"]["render"].get("errors", []),
                    "curation_status": curation_status,
                    "curation_error": case["curation"].get("error"),
                }
            )

    return {"summary": summary, "details": details}


def build_run_report(
    run_doc: dict[str, Any],
    cases: list[dict[str, Any]],
    *,
    max_problem_cases: int = 10,
) -> dict[str, Any]:
    audit = build_audit(cases)
    render_state = run_doc.get("state", {}).get("render", {}) or {}
    curate_state = run_doc.get("state", {}).get("curate", {}) or {}
    batch_state = run_doc.get("state", {}).get("curate_batch", {}) or {}
    evaluate_state = run_doc.get("state", {}).get("evaluate", {}) or {}
    dashboard_state = run_doc.get("state", {}).get("dashboard", {}) or {}
    export_state = run_doc.get("state", {}).get("export", {}) or {}

    curation_summary = audit["summary"]
    problem_cases = audit["details"]
    curation_pending = (
        len(cases)
        - curation_summary["curation_complete"]
        - curation_summary["curation_failed"]
        - curation_summary["curation_skipped"]
    )

    return {
        "run_id": run_doc.get("run_id"),
        "updated_at": run_doc.get("updated_at"),
        "summary": {
            "total_cases": len(cases),
            "render_complete": curation_summary["render_complete"],
            "render_partial": curation_summary["render_partial"],
            "render_failed": curation_summary["render_failed"],
            "curation_complete": curation_summary["curation_complete"],
            "curation_failed": curation_summary["curation_failed"],
            "curation_skipped": curation_summary["curation_skipped"],
            "curation_pending": curation_pending,
            "missing_required_artifacts": curation_summary["missing_required_artifacts"],
            "element_missing_cases": curation_summary["element_missing_cases"],
            "cases_with_unavailable_haplotype_panels": curation_summary["cases_with_unavailable_haplotype_panels"],
        },
        "render": {
            "status": render_state.get("status"),
            "track_mode": (render_state.get("summary") or {}).get("track_mode"),
            "session_manifest": (render_state.get("summary") or {}).get("session_manifest"),
            "tasks": (render_state.get("summary") or {}).get("tasks"),
        },
        "curate": {
            "status": curate_state.get("status"),
            "backend": curate_state.get("backend"),
            "model": curate_state.get("model"),
            "prompt_version": curate_state.get("prompt_version"),
            "summary": curate_state.get("summary"),
        },
        "batch": {
            "status": batch_state.get("status"),
            "model": batch_state.get("model"),
            "prompt_version": batch_state.get("prompt_version"),
            "request_count": batch_state.get("request_count"),
            "batch_id": batch_state.get("batch_id") or batch_state.get("last_batch_id"),
            "ingest_summary": batch_state.get("ingest_summary"),
        },
        "evaluate": {
            "status": evaluate_state.get("status"),
            "prompt_version": evaluate_state.get("prompt_version"),
            "labels_path": evaluate_state.get("labels_path"),
            "summary": evaluate_state.get("summary"),
        },
        "dashboard": {
            "status": dashboard_state.get("status"),
            "file": dashboard_state.get("file"),
            "labels_path": dashboard_state.get("labels_path"),
        },
        "export": {
            "status": export_state.get("status"),
            "files": export_state.get("files"),
        },
        "problem_case_count": len(problem_cases),
        "problem_cases": problem_cases[: max(0, max_problem_cases)],
    }


def build_dashboard_rows(
    run_doc: dict[str, Any],
    cases: list[dict[str, Any]],
    labels_by_case: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    input_fields = run_doc.get("inputs", {}).get("fields", REQUIRED_COLUMNS)
    rows = export_rows(cases, input_fields)
    case_by_id = {case["case_id"]: case for case in cases}
    dashboard_rows: list[dict[str, Any]] = []

    for row in rows:
        case = case_by_id[row["case_id"]]
        label = labels_by_case.get(row["case_id"])
        predicted = str(row.get("decision", "")).strip()
        expected = str((label or {}).get("expected_decision", "")).strip()
        if label:
            if row.get("curation_status") != "complete" or predicted not in DECISIONS:
                evaluation_status = "missing_prediction"
            elif predicted == expected:
                evaluation_status = "correct"
            else:
                evaluation_status = "incorrect"
        else:
            evaluation_status = "unlabeled"

        dashboard_rows.append(
            {
                **row,
                "row_index": case["row_index"],
                "expected_decision": expected,
                "label_notes": str((label or {}).get("notes", "")).strip(),
                "evaluation_status": evaluation_status,
                "region_class": "tandem_repeat_or_difficult" if case_is_tandem_repeat_or_difficult(case) else "other",
                "metadata": {
                    "input": case["input"],
                    "loci": case["loci"],
                    "artifacts": case["evidence"]["artifacts"],
                    "unavailable_haplotype_panels": build_unavailable_haplotype_panels(case),
                    "render_errors": case["evidence"]["render"].get("errors", []),
                },
            }
        )
    return dashboard_rows


def _json_for_html_script(payload: dict[str, Any]) -> str:
    return json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")


def build_dashboard_html(payload: dict[str, Any]) -> str:
    return """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>SV Curation Dashboard</title>
  <style>
    :root {
      --bg: #f5f0e6;
      --bg-accent: #e6dcc7;
      --card: rgba(255, 251, 244, 0.88);
      --card-strong: #fffaf1;
      --ink: #1f2a1f;
      --muted: #5d6a5d;
      --line: rgba(31, 42, 31, 0.12);
      --olive: #5d6b3f;
      --olive-deep: #334222;
      --amber: #b7741f;
      --crimson: #9e4d44;
      --sea: #37686a;
      --chip: #eef1e3;
      --shadow: 0 20px 50px rgba(40, 35, 25, 0.12);
    }

    * { box-sizing: border-box; }
    body {
      margin: 0;
      color: var(--ink);
      background:
        radial-gradient(circle at top left, rgba(93, 107, 63, 0.18), transparent 34%),
        radial-gradient(circle at top right, rgba(55, 104, 106, 0.12), transparent 30%),
        linear-gradient(180deg, #fbf7ef 0%, var(--bg) 100%);
      font-family: "Avenir Next", "Segoe UI", sans-serif;
    }

    .shell {
      max-width: 1680px;
      margin: 0 auto;
      padding: 28px 22px 40px;
    }

    .hero, .panel, .table-shell, .detail-shell {
      background: var(--card);
      border: 1px solid var(--line);
      border-radius: 22px;
      box-shadow: var(--shadow);
      backdrop-filter: blur(8px);
    }

    .hero {
      padding: 24px 26px;
      display: grid;
      gap: 14px;
      margin-bottom: 18px;
      overflow: hidden;
      position: relative;
    }

    .hero::after {
      content: "";
      position: absolute;
      inset: auto -60px -80px auto;
      width: 240px;
      height: 240px;
      border-radius: 50%;
      background: radial-gradient(circle, rgba(183, 116, 31, 0.18), transparent 70%);
      pointer-events: none;
    }

    .eyebrow {
      font-size: 12px;
      letter-spacing: 0.18em;
      text-transform: uppercase;
      color: var(--olive);
      font-weight: 700;
    }

    h1, h2, h3 {
      margin: 0;
      font-family: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", serif;
      font-weight: 700;
      line-height: 1.05;
    }

    h1 { font-size: clamp(30px, 4vw, 52px); }
    h2 { font-size: 22px; }
    h3 { font-size: 16px; }

    .hero-meta, .summary-grid, .filters-grid, .detail-grid {
      display: grid;
      gap: 12px;
    }

    .hero-meta {
      grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    }

    .meta-block {
      padding: 12px 14px;
      border-radius: 16px;
      background: rgba(255, 255, 255, 0.62);
      border: 1px solid rgba(31, 42, 31, 0.08);
    }

    .meta-label, .small-label {
      font-size: 11px;
      text-transform: uppercase;
      letter-spacing: 0.12em;
      color: var(--muted);
      margin-bottom: 6px;
      font-weight: 700;
    }

    .meta-value {
      font-size: 15px;
      line-height: 1.35;
      word-break: break-word;
    }

    .summary-grid {
      grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
      margin-bottom: 18px;
    }

    .summary-card {
      padding: 16px 18px;
      border-radius: 18px;
      background: var(--card-strong);
      border: 1px solid var(--line);
      min-height: 114px;
    }

    .summary-number {
      font-size: 34px;
      font-weight: 800;
      margin-top: 6px;
    }

    .summary-help {
      margin-top: 6px;
      color: var(--muted);
      font-size: 13px;
      line-height: 1.35;
    }

    .layout {
      display: grid;
      grid-template-columns: 320px minmax(0, 1fr) 420px;
      gap: 18px;
      align-items: start;
    }

    .panel, .detail-shell, .table-shell {
      padding: 18px;
    }

    .filters-grid {
      grid-template-columns: 1fr;
    }

    .field {
      display: grid;
      gap: 6px;
    }

    label {
      font-size: 12px;
      text-transform: uppercase;
      letter-spacing: 0.12em;
      color: var(--muted);
      font-weight: 700;
    }

    input[type="search"], select {
      width: 100%;
      border: 1px solid var(--line);
      background: rgba(255, 255, 255, 0.94);
      color: var(--ink);
      border-radius: 12px;
      padding: 11px 12px;
      font-size: 14px;
      outline: none;
    }

    input[type="search"]:focus, select:focus {
      border-color: rgba(55, 104, 106, 0.45);
      box-shadow: 0 0 0 3px rgba(55, 104, 106, 0.14);
    }

    .table-shell {
      min-height: 720px;
      display: grid;
      gap: 14px;
    }

    .toolbar {
      display: flex;
      justify-content: space-between;
      gap: 12px;
      align-items: end;
      flex-wrap: wrap;
    }

    .toolbar-note {
      font-size: 14px;
      color: var(--muted);
    }

    .table-wrap {
      overflow: auto;
      border: 1px solid var(--line);
      border-radius: 16px;
      background: rgba(255, 255, 255, 0.74);
    }

    table {
      width: 100%;
      border-collapse: collapse;
      min-width: 1080px;
    }

    th, td {
      padding: 12px 14px;
      border-bottom: 1px solid rgba(31, 42, 31, 0.08);
      vertical-align: top;
      text-align: left;
      font-size: 13px;
      line-height: 1.35;
    }

    th {
      position: sticky;
      top: 0;
      background: #f1ecdf;
      z-index: 1;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      font-size: 11px;
      color: var(--muted);
    }

    tbody tr {
      cursor: pointer;
      transition: background 120ms ease, transform 120ms ease;
    }

    tbody tr:hover {
      background: rgba(93, 107, 63, 0.08);
    }

    tbody tr.selected {
      background: rgba(55, 104, 106, 0.12);
      box-shadow: inset 4px 0 0 var(--sea);
    }

    .badge-row {
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
    }

    .badge {
      display: inline-flex;
      align-items: center;
      justify-content: center;
      min-height: 26px;
      border-radius: 999px;
      padding: 4px 10px;
      font-size: 12px;
      font-weight: 700;
      letter-spacing: 0.01em;
      background: var(--chip);
      color: var(--olive-deep);
      border: 1px solid rgba(31, 42, 31, 0.08);
      white-space: nowrap;
    }

    .decision-benchmark_correct { background: rgba(93, 107, 63, 0.18); color: var(--olive-deep); }
    .decision-comparison_correct { background: rgba(55, 104, 106, 0.16); color: #1e4b4d; }
    .decision-unsure { background: rgba(183, 116, 31, 0.18); color: #7a4d12; }
    .eval-correct { background: rgba(93, 107, 63, 0.18); color: var(--olive-deep); }
    .eval-incorrect { background: rgba(158, 77, 68, 0.16); color: #743128; }
    .eval-missing_prediction { background: rgba(183, 116, 31, 0.18); color: #7a4d12; }
    .eval-unlabeled { background: rgba(93, 106, 93, 0.12); color: var(--muted); }

    .mono, pre {
      font-family: "SFMono-Regular", "Menlo", "Consolas", monospace;
    }

    .detail-shell {
      position: sticky;
      top: 18px;
      display: grid;
      gap: 16px;
      max-height: calc(100vh - 36px);
      overflow: auto;
    }

    .detail-grid {
      grid-template-columns: repeat(2, minmax(0, 1fr));
    }

    .detail-card {
      padding: 14px;
      border-radius: 16px;
      border: 1px solid var(--line);
      background: rgba(255, 255, 255, 0.74);
    }

    .detail-card.full {
      grid-column: 1 / -1;
    }

    pre {
      margin: 0;
      white-space: pre-wrap;
      word-break: break-word;
      font-size: 12px;
      line-height: 1.5;
      color: #223022;
    }

    .empty-state {
      padding: 18px;
      border-radius: 16px;
      background: rgba(255, 255, 255, 0.78);
      color: var(--muted);
      border: 1px dashed rgba(31, 42, 31, 0.16);
      line-height: 1.45;
    }

    .muted {
      color: var(--muted);
    }

    @media (max-width: 1320px) {
      .layout {
        grid-template-columns: 280px minmax(0, 1fr);
      }

      .detail-shell {
        grid-column: 1 / -1;
        position: static;
        max-height: none;
      }
    }

    @media (max-width: 920px) {
      .shell { padding: 18px 14px 30px; }
      .layout { grid-template-columns: 1fr; }
      .table-wrap { max-height: none; }
      table { min-width: 900px; }
    }
  </style>
</head>
<body>
  <div class="shell">
    <section class="hero">
      <div class="eyebrow">SV Curation Dashboard</div>
      <h1 id="title">Run</h1>
      <div class="hero-meta" id="heroMeta"></div>
    </section>

    <section class="summary-grid" id="summaryGrid"></section>

    <section class="layout">
      <aside class="panel">
        <div class="eyebrow">Filters</div>
        <h2 style="margin: 8px 0 14px;">Slice By Classification And Metadata</h2>
        <div class="filters-grid">
          <div class="field">
            <label for="search">Search</label>
            <input id="search" type="search" placeholder="case id, rationale, notes, SV type">
          </div>
          <div class="field">
            <label for="predictedFilter">Predicted</label>
            <select id="predictedFilter"></select>
          </div>
          <div class="field">
            <label for="expectedFilter">Expected</label>
            <select id="expectedFilter"></select>
          </div>
          <div class="field">
            <label for="evaluationFilter">Evaluation</label>
            <select id="evaluationFilter"></select>
          </div>
          <div class="field">
            <label for="statusFilter">Curation Status</label>
            <select id="statusFilter"></select>
          </div>
          <div class="field">
            <label for="svtypeFilter">SV Type</label>
            <select id="svtypeFilter"></select>
          </div>
          <div class="field">
            <label for="directionFilter">unique_to</label>
            <select id="directionFilter"></select>
          </div>
          <div class="field">
            <label for="regionFilter">Region Class</label>
            <select id="regionFilter"></select>
          </div>
          <div class="field">
            <label for="backendFilter">Backend</label>
            <select id="backendFilter"></select>
          </div>
          <div class="field">
            <label for="modelFilter">Model</label>
            <select id="modelFilter"></select>
          </div>
          <div class="field">
            <label for="promptFilter">Prompt Version</label>
            <select id="promptFilter"></select>
          </div>
        </div>
      </aside>

      <main class="table-shell">
        <div class="toolbar">
          <div>
            <div class="eyebrow">Cases</div>
            <h2 style="margin-top: 8px;">Predictions, Expected Labels, And Rationale</h2>
          </div>
          <div class="toolbar-note" id="showingNote"></div>
        </div>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>Case</th>
                <th>Predicted</th>
                <th>Expected</th>
                <th>Evaluation</th>
                <th>SV Type</th>
                <th>unique_to</th>
                <th>Region</th>
                <th>Model</th>
                <th>Prompt</th>
                <th>Rationale</th>
              </tr>
            </thead>
            <tbody id="tableBody"></tbody>
          </table>
        </div>
      </main>

      <aside class="detail-shell">
        <div>
          <div class="eyebrow">Detail</div>
          <h2 style="margin-top: 8px;">Selected Case</h2>
        </div>
        <div id="detailEmpty" class="empty-state">Choose a case row to inspect the panel assessments, rationale, metadata, expected label, and evidence summary.</div>
        <div id="detailBody" style="display:none;">
          <div class="detail-grid">
            <div class="detail-card">
              <div class="small-label">Case</div>
              <div class="meta-value" id="detailCase"></div>
            </div>
            <div class="detail-card">
              <div class="small-label">Classification</div>
              <div class="badge-row" id="detailBadges"></div>
            </div>
            <div class="detail-card">
              <div class="small-label">Metadata</div>
              <pre id="detailMetaSummary"></pre>
            </div>
            <div class="detail-card">
              <div class="small-label">Loci</div>
              <pre id="detailLoci"></pre>
            </div>
            <div class="detail-card full">
              <div class="small-label">Panel Assessments</div>
              <pre id="detailPanelAssessments"></pre>
            </div>
            <div class="detail-card full">
              <div class="small-label">Rationale Text</div>
              <pre id="detailRationale"></pre>
            </div>
            <div class="detail-card full">
              <div class="small-label">Evidence Summary</div>
              <pre id="detailEvidenceSummary"></pre>
            </div>
            <div class="detail-card full">
              <div class="small-label">Label Notes</div>
              <pre id="detailNotes"></pre>
            </div>
            <div class="detail-card full">
              <div class="small-label">Raw Metadata</div>
              <pre id="detailMetadataJson"></pre>
            </div>
          </div>
        </div>
      </aside>
    </section>
  </div>

  <script>
    const dashboardData = __DATA__;

    const state = {
      search: "",
      predicted: "",
      expected: "",
      evaluation: "",
      curationStatus: "",
      svtype: "",
      uniqueTo: "",
      region: "",
      backend: "",
      model: "",
      prompt: "",
      selectedCaseId: null,
    };

    const controls = {
      search: document.getElementById("search"),
      predicted: document.getElementById("predictedFilter"),
      expected: document.getElementById("expectedFilter"),
      evaluation: document.getElementById("evaluationFilter"),
      curationStatus: document.getElementById("statusFilter"),
      svtype: document.getElementById("svtypeFilter"),
      uniqueTo: document.getElementById("directionFilter"),
      region: document.getElementById("regionFilter"),
      backend: document.getElementById("backendFilter"),
      model: document.getElementById("modelFilter"),
      prompt: document.getElementById("promptFilter"),
    };

    function uniqueValues(field) {
      return [...new Set(dashboardData.rows.map((row) => String(row[field] || "").trim()).filter(Boolean))].sort();
    }

    function populateSelect(select, values) {
      select.innerHTML = "";
      const allOption = document.createElement("option");
      allOption.value = "";
      allOption.textContent = "All";
      select.appendChild(allOption);
      values.forEach((value) => {
        const option = document.createElement("option");
        option.value = value;
        option.textContent = value;
        select.appendChild(option);
      });
    }

    function truncate(text, length = 100) {
      const value = String(text || "").trim();
      if (value.length <= length) return value;
      return value.slice(0, Math.max(0, length - 1)).trimEnd() + "…";
    }

    function badgeClass(prefix, value) {
      return `${prefix}-${String(value || "").replace(/[^a-zA-Z0-9_]+/g, "_")}`;
    }

    function matchesRow(row) {
      if (state.predicted && row.decision !== state.predicted) return false;
      if (state.expected && row.expected_decision !== state.expected) return false;
      if (state.evaluation && row.evaluation_status !== state.evaluation) return false;
      if (state.curationStatus && row.curation_status !== state.curationStatus) return false;
      if (state.svtype && row.SVTYPE !== state.svtype) return false;
      if (state.uniqueTo && row.unique_to !== state.uniqueTo) return false;
      if (state.region && row.region_class !== state.region) return false;
      if (state.backend && row.backend !== state.backend) return false;
      if (state.model && row.model !== state.model) return false;
      if (state.prompt && row.prompt_version !== state.prompt) return false;
      if (!state.search) return true;

      const haystack = [
        row.case_id,
        row.decision,
        row.expected_decision,
        row.evaluation_status,
        row.SVTYPE,
        row.unique_to,
        row.sv_cat,
        row.TR_anno,
        row.backend,
        row.model,
        row.prompt_version,
        row.ref_panel_assessment,
        row.mat_panel_assessment,
        row.pat_panel_assessment,
        row.rationale_text,
        row.evidence_summary,
        row.label_notes,
      ].join("\\n").toLowerCase();
      return haystack.includes(state.search.toLowerCase());
    }

    function filteredRows() {
      return dashboardData.rows.filter(matchesRow);
    }

    function renderHero() {
      document.getElementById("title").textContent = dashboardData.run_id;
      const heroMeta = document.getElementById("heroMeta");
      const metaItems = [
        ["Generated", dashboardData.generated_at],
        ["Labels", dashboardData.labels_path],
        ["Backend", dashboardData.evaluate_report.backend || "n/a"],
        ["Model", dashboardData.evaluate_report.model || "n/a"],
        ["Prompt", dashboardData.evaluate_report.prompt_version || "n/a"],
      ];
      heroMeta.innerHTML = "";
      metaItems.forEach(([label, value]) => {
        const block = document.createElement("div");
        block.className = "meta-block";
        block.innerHTML = `<div class="meta-label">${label}</div><div class="meta-value">${value || "n/a"}</div>`;
        heroMeta.appendChild(block);
      });
    }

    function renderSummary(rows) {
      const report = dashboardData.evaluate_report;
      const summary = report.summary || {};
      const filteredCorrect = rows.filter((row) => row.evaluation_status === "correct").length;
      const filteredIncorrect = rows.filter((row) => row.evaluation_status === "incorrect").length;
      const filteredMissing = rows.filter((row) => row.evaluation_status === "missing_prediction").length;
      const filteredUnlabeled = rows.filter((row) => row.evaluation_status === "unlabeled").length;
      const grid = document.getElementById("summaryGrid");
      grid.innerHTML = "";

      const cards = [
        ["Agreement", summary.agreement_rate == null ? "n/a" : `${(summary.agreement_rate * 100).toFixed(1)}%`, `${summary.correct || 0} correct of ${summary.scored_cases || 0} scored`],
        ["Filtered", String(rows.length), `of ${dashboardData.rows.length} total dashboard rows`],
        ["Correct", String(filteredCorrect), "filtered cases with predicted decision matching expected label"],
        ["Incorrect", String(filteredIncorrect), "filtered cases with labeled disagreement"],
        ["Missing Prediction", String(filteredMissing), "filtered labeled cases that were not completed"],
        ["Unlabeled", String(filteredUnlabeled), "filtered cases that are not in the labels file"],
      ];

      cards.forEach(([label, number, help]) => {
        const card = document.createElement("div");
        card.className = "summary-card";
        card.innerHTML = `<div class="small-label">${label}</div><div class="summary-number">${number}</div><div class="summary-help">${help}</div>`;
        grid.appendChild(card);
      });
    }

    function renderTable(rows) {
      const tbody = document.getElementById("tableBody");
      tbody.innerHTML = "";
      rows.forEach((row) => {
        const tr = document.createElement("tr");
        if (row.case_id === state.selectedCaseId) tr.classList.add("selected");
        tr.innerHTML = `
          <td class="mono">${row.case_id}</td>
          <td><span class="badge ${badgeClass("decision", row.decision || "missing")}">${row.decision || "n/a"}</span></td>
          <td><span class="badge ${badgeClass("decision", row.expected_decision || "missing")}">${row.expected_decision || "n/a"}</span></td>
          <td><span class="badge ${badgeClass("eval", row.evaluation_status)}">${row.evaluation_status}</span></td>
          <td>${row.SVTYPE || "n/a"}</td>
          <td>${row.unique_to || "n/a"}</td>
          <td>${row.region_class}</td>
          <td>${row.model || "n/a"}</td>
          <td>${row.prompt_version || "n/a"}</td>
          <td>${truncate(row.rationale_text || row.curation_error || "", 130)}</td>
        `;
        tr.addEventListener("click", () => {
          state.selectedCaseId = row.case_id;
          render();
        });
        tbody.appendChild(tr);
      });
      document.getElementById("showingNote").textContent = `Showing ${rows.length} of ${dashboardData.rows.length} rows`;
    }

    function renderDetail(rows) {
      const selected = rows.find((row) => row.case_id === state.selectedCaseId) || rows[0] || null;
      const empty = document.getElementById("detailEmpty");
      const body = document.getElementById("detailBody");
      if (!selected) {
        empty.style.display = "block";
        body.style.display = "none";
        return;
      }
      state.selectedCaseId = selected.case_id;
      empty.style.display = "none";
      body.style.display = "block";

      document.getElementById("detailCase").textContent = selected.case_id;
      const detailBadges = document.getElementById("detailBadges");
      detailBadges.innerHTML = "";
      [
        [selected.decision || "n/a", badgeClass("decision", selected.decision || "missing")],
        [selected.expected_decision || "unlabeled", badgeClass("decision", selected.expected_decision || "missing")],
        [selected.evaluation_status, badgeClass("eval", selected.evaluation_status)],
      ].forEach(([text, cls]) => {
        const span = document.createElement("span");
        span.className = `badge ${cls}`;
        span.textContent = text;
        detailBadges.appendChild(span);
      });

      const metaSummary = {
        row_index: selected.row_index,
        unique_to: selected.unique_to,
        sv_cat: selected.sv_cat,
        SVTYPE: selected.SVTYPE,
        TR_anno: selected.TR_anno,
        region_class: selected.region_class,
        backend: selected.backend,
        model: selected.model,
        prompt_version: selected.prompt_version,
        curation_status: selected.curation_status,
        confidence_note: selected.confidence_note,
      };
      const panelAssessments = {
        ref_panel_assessment: selected.ref_panel_assessment || "n/a",
        mat_panel_assessment: selected.mat_panel_assessment || "n/a",
        pat_panel_assessment: selected.pat_panel_assessment || "n/a",
      };

      document.getElementById("detailMetaSummary").textContent = JSON.stringify(metaSummary, null, 2);
      document.getElementById("detailLoci").textContent = JSON.stringify(selected.metadata.loci, null, 2);
      document.getElementById("detailPanelAssessments").textContent = JSON.stringify(panelAssessments, null, 2);
      document.getElementById("detailRationale").textContent = selected.rationale_text || selected.curation_error || "n/a";
      document.getElementById("detailEvidenceSummary").textContent = selected.evidence_summary || "n/a";
      document.getElementById("detailNotes").textContent = selected.label_notes || "n/a";
      document.getElementById("detailMetadataJson").textContent = JSON.stringify(selected.metadata, null, 2);
    }

    function render() {
      const rows = filteredRows();
      renderSummary(rows);
      renderTable(rows);
      renderDetail(rows);
    }

    function initializeControls() {
      populateSelect(controls.predicted, uniqueValues("decision"));
      populateSelect(controls.expected, uniqueValues("expected_decision"));
      populateSelect(controls.evaluation, uniqueValues("evaluation_status"));
      populateSelect(controls.curationStatus, uniqueValues("curation_status"));
      populateSelect(controls.svtype, uniqueValues("SVTYPE"));
      populateSelect(controls.uniqueTo, uniqueValues("unique_to"));
      populateSelect(controls.region, uniqueValues("region_class"));
      populateSelect(controls.backend, uniqueValues("backend"));
      populateSelect(controls.model, uniqueValues("model"));
      populateSelect(controls.prompt, uniqueValues("prompt_version"));

      controls.search.addEventListener("input", (event) => { state.search = event.target.value; render(); });
      controls.predicted.addEventListener("change", (event) => { state.predicted = event.target.value; render(); });
      controls.expected.addEventListener("change", (event) => { state.expected = event.target.value; render(); });
      controls.evaluation.addEventListener("change", (event) => { state.evaluation = event.target.value; render(); });
      controls.curationStatus.addEventListener("change", (event) => { state.curationStatus = event.target.value; render(); });
      controls.svtype.addEventListener("change", (event) => { state.svtype = event.target.value; render(); });
      controls.uniqueTo.addEventListener("change", (event) => { state.uniqueTo = event.target.value; render(); });
      controls.region.addEventListener("change", (event) => { state.region = event.target.value; render(); });
      controls.backend.addEventListener("change", (event) => { state.backend = event.target.value; render(); });
      controls.model.addEventListener("change", (event) => { state.model = event.target.value; render(); });
      controls.prompt.addEventListener("change", (event) => { state.prompt = event.target.value; render(); });
    }

    renderHero();
    initializeControls();
    render();
  </script>
</body>
</html>
""".replace("__DATA__", _json_for_html_script(payload))


def cmd_audit(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    _ = load_run(run_dir)
    cases = load_cases(run_dir)

    progress(f"audit: scanning run={args.run_id} for missing artifacts and curation failures")
    report = build_audit(cases)
    progress(
        f"audit: total_cases={report['summary']['total_cases']} "
        f"missing_required_artifacts={report['summary']['missing_required_artifacts']} "
        f"curation_failed={report['summary']['curation_failed']}"
    )
    print(json.dumps(report, indent=2))

    if args.strict:
        issues = report["summary"]["missing_required_artifacts"] + report["summary"]["curation_failed"]
        if issues > 0:
            return 1
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)

    progress(f"report: building compact summary for run={args.run_id}")
    report = build_run_report(run_doc, cases, max_problem_cases=args.max_problem_cases)
    if args.out:
        out_path = Path(args.out).resolve()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        write_json(out_path, report)
        progress(f"report: wrote JSON report to {out_path}", verbose=True)

    progress(
        f"report: total_cases={report['summary']['total_cases']} "
        f"curation_complete={report['summary']['curation_complete']} "
        f"curation_failed={report['summary']['curation_failed']}"
    )
    print(json.dumps(report, indent=2))
    return 0


def cmd_dashboard(args: argparse.Namespace) -> int:
    runs_dir = Path(args.runs_dir).resolve()
    run_dir = run_dir_path(runs_dir, args.run_id)
    run_doc = load_run(run_dir)
    cases = load_cases(run_dir)
    paths = run_paths(run_dir)

    labels_path_text = args.labels or str(run_doc.get("state", {}).get("evaluate", {}).get("labels_path", "")).strip()
    if not labels_path_text:
        raise CurationError("No labels path available. Run evaluate first or pass --labels.")
    labels_path = Path(labels_path_text).resolve()
    if not labels_path.exists():
        raise CurationError(f"Labels file not found: {labels_path}")

    progress(f"dashboard: building HTML for run={args.run_id} labels={labels_path}")

    labels_by_case = load_expected_labels(labels_path)
    evaluate_report = build_evaluation_report(run_doc, cases, labels_by_case, labels_path)
    dashboard_rows = build_dashboard_rows(run_doc, cases, labels_by_case)
    report = build_run_report(run_doc, cases, max_problem_cases=args.max_problem_cases)

    if args.out:
        out_path = Path(args.out).resolve()
    else:
        ensure_dir(paths["dashboard_dir"])
        out_path = paths["dashboard_dir"] / f"{args.run_id}_evaluate_dashboard.html"

    payload = {
        "run_id": args.run_id,
        "generated_at": iso_now(),
        "labels_path": str(labels_path),
        "evaluate_report": evaluate_report,
        "run_report": report,
        "rows": dashboard_rows,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(build_dashboard_html(payload), encoding="utf-8")

    run_doc["updated_at"] = iso_now()
    run_doc.setdefault("state", {})["dashboard"] = {
        "status": "complete",
        "completed_at": iso_now(),
        "file": str(out_path),
        "labels_path": str(labels_path),
        "row_count": len(dashboard_rows),
    }
    save_run(run_dir, run_doc)

    progress(f"dashboard: wrote {len(dashboard_rows)} row(s) to {out_path}")
    print(json.dumps({"ok": True, "file": str(out_path), "row_count": len(dashboard_rows)}, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="curate-sv", description="CLI-first SV curation workflow")
    parser.add_argument("--runs-dir", default="./sv_curation_runs", help="Directory to store run workspaces")
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress progress logs on stderr and only emit final JSON output plus errors",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Emit extra progress detail on stderr for skipped cases, fallbacks, and file writes",
    )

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
    p_curate.add_argument(
        "--codex-reasoning-effort",
        choices=["minimal", "low", "medium", "high"],
        default="high",
        help="Override Codex CLI model_reasoning_effort to avoid incompatible global config values",
    )
    p_curate.add_argument(
        "--background",
        action="store_true",
        help="Use OpenAI Responses background mode and poll until each case reaches a terminal state",
    )
    p_curate.add_argument(
        "--poll-interval-sec",
        type=float,
        default=2.0,
        help="Polling interval used with --background and when resuming stored OpenAI response ids",
    )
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

    p_evaluate = subparsers.add_parser("evaluate", help="Score curation output against adjudicated labels")
    p_evaluate.add_argument("--run-id", required=True)
    p_evaluate.add_argument("--labels", required=True, help="JSONL/JSON/TSV/CSV file with case_id and expected decision")
    p_evaluate.add_argument("--out", default=None, help="Optional path to write the evaluation report as JSON")
    p_evaluate.add_argument("--min-agreement", type=float, default=None)
    p_evaluate.add_argument("--strict", action="store_true", help="Exit non-zero on disagreements or missing labeled predictions")
    p_evaluate.set_defaults(func=cmd_evaluate)

    p_report = subparsers.add_parser("report", help="Print a compact per-run status report")
    p_report.add_argument("--run-id", required=True)
    p_report.add_argument("--out", default=None, help="Optional path to write the report as JSON")
    p_report.add_argument("--max-problem-cases", type=int, default=10)
    p_report.set_defaults(func=cmd_report)

    p_dashboard = subparsers.add_parser("dashboard", help="Generate a static HTML dashboard for evaluation results")
    p_dashboard.add_argument("--run-id", required=True)
    p_dashboard.add_argument("--labels", default=None, help="Optional labels file. If omitted, uses labels_path from evaluate state.")
    p_dashboard.add_argument("--out", default=None, help="Optional output HTML path")
    p_dashboard.add_argument("--max-problem-cases", type=int, default=10)
    p_dashboard.set_defaults(func=cmd_dashboard)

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
    configure_progress_logging(quiet=bool(getattr(args, "quiet", False)), verbose=bool(getattr(args, "verbose", False)))

    try:
        return int(args.func(args))
    except CurationError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


def main_cli() -> None:
    raise SystemExit(main())


if __name__ == "__main__":
    main_cli()
