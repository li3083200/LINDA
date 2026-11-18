#!/usr/bin/env bash
# Download the MFEprimer 3.2.7 binary into ./bin (Linux x86-64 or macOS).
# MFEprimer 3.2.7 の実行ファイルを ./bin にダウンロードする（Linux x86-64 または macOS）。
# Apple silicon では Intel 版を Rosetta 2 で動かす。終わったら ./bin を PATH に加える。
set -euo pipefail
v=3.2.7
case "$(uname -s)-$(uname -m)" in
  Linux-x86_64) f=mfeprimer-$v-linux-amd64 ;;
  Darwin-x86_64) f=mfeprimer-$v-darwin-10.6-amd64 ;;
  Darwin-arm64) f=mfeprimer-$v-darwin-10.6-amd64 ;;   # runs under Rosetta 2
  *) echo "Unsupported platform; see https://github.com/quwubin/MFEprimer-3.0/releases"; exit 1 ;;
esac
mkdir -p bin
curl -fsSL -o bin/mfeprimer.gz "https://github.com/quwubin/MFEprimer-3.0/releases/download/v$v/$f.gz"
gunzip -f bin/mfeprimer.gz && chmod +x bin/mfeprimer
echo "Installed $(bin/mfeprimer version). Add $(pwd)/bin to PATH:  export PATH=\"$(pwd)/bin:\$PATH\""
