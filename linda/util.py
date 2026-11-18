"""Common utilities: logging, checks for external programs, running shell commands.

共通の補助関数：ログ出力、外部プログラムの確認、シェルコマンドの実行。
"""
import logging, os, shutil, subprocess, sys

# Logger shared by all modules; messages go to the screen and to <outdir>/<name>.log.
# 全モジュール共通のロガー。画面と <outdir>/<name>.log に出力する。
log = logging.getLogger("linda")


def setup_logging(path=None, verbose=False):
    """Set up logging to the screen (stderr) and, if `path` is given, to a log file.

    画面（標準エラー出力）と、path を指定した場合はログファイルへの出力を設定する。

    path    : log file path / ログファイルのパス
    verbose : also show DEBUG messages (executed commands) on the screen
              DEBUG（実行したコマンド）も画面に表示するか。ファイルには常に記録する
    """
    log.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(message)s", "%Y-%m-%d %H:%M:%S")
    h = logging.StreamHandler(sys.stderr)                     # screen / 画面
    h.setLevel(logging.DEBUG if verbose else logging.INFO)
    h.setFormatter(fmt)
    log.addHandler(h)
    if path:
        fh = logging.FileHandler(path)                        # log file / ログファイル
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(fmt)
        log.addHandler(fh)


def need(*tools):
    """Stop with an error message if any of the given programs is not found in PATH.

    指定したプログラムが PATH に見つからなければ、エラーで停止する。
    """
    missing = [t for t in tools if shutil.which(t) is None]   # programs not found / 見つからないプログラム
    if missing:
        sys.exit("ERROR: required program(s) not found in PATH: " + ", ".join(missing)
                 + "\nSee README.md (Installation).")


def tool_version(cmd):
    """Return the first line printed by a version command (e.g. 'samtools --version'); '?' on failure.

    版を表示するコマンドの出力の1行目を返す。失敗したら '?'。
    Non-UTF-8 output is replaced rather than raising an error.
    UTF-8 でない出力は置き換えて読む（エラーにしない）。
    """
    try:
        p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", timeout=60)
        return p.stdout.strip().splitlines()[0] if p.stdout.strip() else "?"
    except Exception:
        return "?"


def run(cmd, **kw):
    """Run a shell command (bash, pipefail) and stop on error.

    シェルコマンドを bash で実行する（pipefail：パイプの途中の失敗も検出）。失敗したら停止する。
    The command is recorded in the log file (DEBUG level). / コマンドはログファイルに記録する。
    """
    log.debug("$ " + cmd)
    p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], **kw)
    if p.returncode != 0:
        sys.exit(f"ERROR: command failed (exit {p.returncode}):\n  {cmd}")
    return p


def done(path, force=False):
    """True if `path` already exists and is not empty (so the step can be skipped), unless force=True.

    path が既にあり空でなければ True（その段階を省略できる）。force=True なら常に False（やり直す）。
    This makes interrupted runs resumable. / 中断した実行を途中から再開できるようにするため。
    """
    return (not force) and os.path.exists(path) and os.path.getsize(path) > 0
