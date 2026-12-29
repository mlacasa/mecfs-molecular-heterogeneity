"""Small provenance helpers: tracked source only, no traversal of RNA data."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
import subprocess


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            value.update(block)
    return value.hexdigest()


def git_state(root):
    def git(*args):
        proc = subprocess.run(["git", "-C", str(root), *args], capture_output=True,
                              text=True, encoding="utf-8", errors="replace", timeout=30)
        if proc.returncode:
            raise ValueError(proc.stderr.strip() or "Git provenance unavailable")
        return proc.stdout.strip()
    return {"git_commit": git("rev-parse", "HEAD"),
            "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "git_dirty": bool(git("status", "--porcelain", "--untracked-files=normal"))}


def environment_evidence(root, name):
    if name not in ("bulk_r", "bulk_python", "scrna_python", "scrna_pilot_python", "scrna_annotation_r", "mean_models_python", "alphagenome_python", "longread"):
        raise ValueError("Choose a known environment profile")
    profile = json.loads((root / "environments" / name / "profile.json").read_text(encoding="utf-8"))
    for path in sorted((root / "00_admin/environment_validations").glob("*.json"), reverse=True):
        record = json.loads(path.read_text(encoding="utf-8"))
        if record.get("environment") != name or record.get("host") != platform.node():
            continue
        if record.get("status") != "VALIDATED" or record.get("platform") != platform.system():
            continue
        lock = root / record["lock_file"]
        if not lock.is_file() or digest(lock) != record["lock_sha256"]:
            continue
        expected = profile["lock_files"].get(platform.system())
        if expected != record["lock_file"]:
            continue
        runtime = record["runtime"]
        if name in ("bulk_r", "scrna_annotation_r"):
            lib = json.dumps(runtime["library"].replace("\\", "/"))
            code = (f'x<-installed.packages(lib.loc={lib}); p<-as.list(x[,"Version"]); names(p)<-x[,"Package"]; '
                    f'.libPaths(c({lib},.Library)); '
                    'cat(jsonlite::toJSON(list(version=as.character(getRversion()),packages=p),auto_unbox=TRUE))')
            command = [runtime["executable"], "--vanilla", "-e", code]
        else:
            code = ('import json,platform; from importlib import metadata; '
                    'print(json.dumps({"version":platform.python_version(),"packages":'
                    '{d.metadata["Name"].lower().replace("_","-"):d.version for d in metadata.distributions()}}))')
            command = [runtime["executable"], "-I", "-c", code]
        try:
            result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", timeout=45)
            current = json.loads(result.stdout) if result.returncode == 0 else None
        except (OSError, ValueError, subprocess.TimeoutExpired):
            current = None
        if not current or current["version"] != runtime["version"] or current["packages"] != record["installed_packages"]:
            raise ValueError(f"Environment changed since validation: {name}; restore and revalidate")
        return {"environment": name, "validation_file": path.relative_to(root).as_posix(),
                "validation_sha256": digest(path), "lock_file": record["lock_file"],
                "lock_sha256": record["lock_sha256"], "runtime": record["runtime"]}
    raise ValueError(f"No current validated environment on this host: {name}; resolve/restore and smoke-test first")


def protocol_evidence(root):
    path = root / "05_analysis/PROTOCOL_REGISTRY.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    if record.get("status") != "FROZEN":
        raise ValueError("Definitive inference/replication requires a frozen protocol")
    if not record.get("version") or not record.get("files"):
        raise ValueError("Frozen protocol needs version and file hashes")
    for row in record["files"]:
        source = (root / row["path"]).resolve()
        if root.resolve() not in source.parents or digest(source) != row["sha256"]:
            raise ValueError("Frozen protocol file changed")
    return {"version": record["version"], "registry_sha256": digest(path), "files": record["files"]}


def utc_now():
    return datetime.now(timezone.utc).isoformat()
