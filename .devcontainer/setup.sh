#!/usr/bin/env bash
set -euo pipefail

# Docker volume mounts are initially owned by root
mkdir -p .pixi
if [ ! -w .pixi ]; then
    sudo chown -R "$(id -u):$(id -g)" .pixi
fi

pixi install
pixi run prek install --install-hooks
