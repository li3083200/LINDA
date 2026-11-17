import logging, os, shutil, subprocess, sys

log = logging.getLogger("linda")


def setup_logging(path=None, verbose=False):
    log.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(message)s", "%Y-%m-%d %H:%M:%S")
    h = logging.StreamHandler(sys.stderr)
    h.setLevel(logging.DEBUG if verbose else logging.INFO)
    h.setFormatter(fmt)
    log.addHandler(h)
    if path:
        fh = logging.FileHandler(path)
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(fmt)
        log.addHandler(fh)


def need(*tools):
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        sys.exit("ERROR: required program(s) not found in PATH: " + ", ".join(missing)
                 + "\nSee README.md (Installation).")


def tool_version(cmd):
    try:
        p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", timeout=60)
        return p.stdout.strip().splitlines()[0] if p.stdout.strip() else "?"
    except Exception:
        return "?"


def run(cmd, **kw):
    """Run a shell command (bash, pipefail) and stop on error."""
    log.debug("$ " + cmd)
    p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], **kw)
    if p.returncode != 0:
        sys.exit(f"ERROR: command failed (exit {p.returncode}):\n  {cmd}")
    return p


def done(path, force=False):
    return (not force) and os.path.exists(path) and os.path.getsize(path) > 0
