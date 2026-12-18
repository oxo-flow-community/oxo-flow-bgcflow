"""Shared helpers for executing expanded oxo-flow rule shells in temp dirs."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ENTRY = REPO / "main.oxoflow"


def oxo_bin():
    return os.environ.get("OXO", "oxo-flow")


def python_bin():
    configured = os.environ.get("BGC_TEST_PYTHON")
    if configured:
        return shutil.which(configured) or configured
    return sys.executable


def python_has_modules(*modules):
    code = "import " + ", ".join(modules)
    proc = subprocess.run(
        [python_bin(), "-c", code],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc.returncode == 0


def render_command(rule_name, args=None):
    """Return (shell_command, status) expanded by oxo-flow dry-run --json."""
    cmd = [oxo_bin(), "dry-run", str(ENTRY), "--json"]
    for key, value in (args or {}).items():
        if isinstance(value, bool):
            value = "true" if value else "false"
        cmd.extend(["--arg", f"{key}={value}"])
    proc = subprocess.run(
        cmd, cwd=str(REPO), capture_output=True, text=True, timeout=120
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"dry-run failed for {rule_name}: rc={proc.returncode}\n"
            f"stderr:\n{proc.stderr[-3000:]}"
        )
    data = json.loads(proc.stdout)
    for item in data["plan"]:
        if item["name"] == rule_name:
            return item["command"], item["status"]
    raise KeyError(f"rule not found in plan: {rule_name}")


def make_workdir(tmp_path, link_config=True):
    workdir = Path(tmp_path)
    workdir.mkdir(parents=True, exist_ok=True)
    scripts = workdir / "scripts"
    if not scripts.exists():
        scripts.symlink_to(REPO / "scripts", target_is_directory=True)
    if link_config and not (workdir / "config").exists():
        (workdir / "config").symlink_to(REPO / "config", target_is_directory=True)
    (workdir / "bin").mkdir(exist_ok=True)
    return workdir


def write_executable(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)
    return path


def install_python_wrapper(workdir, python=None):
    target = python or python_bin()
    return write_executable(
        Path(workdir) / "bin" / "python",
        '#!/usr/bin/env bash\nexec "{}" "$@"\n'.format(target),
    )


def run_rule(workdir, command, env=None, timeout=120, script_name=".rule.sh"):
    workdir = Path(workdir)
    script = workdir / script_name
    script.write_text(command)
    run_env = os.environ.copy()
    bin_dir = workdir / "bin"
    run_env["PATH"] = f"{bin_dir}:{run_env.get('PATH', '')}"
    for key, value in (env or {}).items():
        run_env[key] = str(value)
    proc = subprocess.run(
        ["bash", str(script)],
        cwd=str(workdir),
        env=run_env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    proc.workdir = workdir  # type: ignore[attr-defined]
    return proc


def symlinks_under(root):
    root = Path(root)
    if not root.exists():
        return []
    return sorted(p for p in root.rglob("*") if p.is_symlink())


def remove_workdir(workdir):
    shutil.rmtree(workdir, ignore_errors=True)
