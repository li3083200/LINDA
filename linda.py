#!/usr/bin/env python3
"""Run LINDA without installing: python3 linda.py -h

インストールせずに LINDA を実行するための入口：python3 linda.py -h
(This file only calls linda.cli.main(); all processing is in the linda/ package.
 このファイルは linda.cli.main() を呼ぶだけで、処理はすべて linda/ パッケージにある。)
"""
from linda.cli import main
main()
