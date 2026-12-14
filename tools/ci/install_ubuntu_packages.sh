#!/usr/bin/env bash
# On GitHub's Ubuntu 24.04 runners all dependencies below come from Ubuntu.
# Exclude optional vendor repositories (including packages.microsoft.com)
# without editing system source files or weakening signature verification.
set -euo pipefail
if [[ $# -eq 0 ]]; then
  echo "Usage: $0 package [package ...]" >&2
  exit 2
fi
source_file=/etc/apt/sources.list.d/ubuntu.sources
if [[ ! -r "$source_file" ]]; then
  echo "Expected Ubuntu deb822 source file missing: $source_file" >&2
  exit 1
fi
opts=(-o "Dir::Etc::sourcelist=$source_file" -o "Dir::Etc::sourceparts=-" -o "Acquire::Retries=3")
sudo apt-get "${opts[@]}" -o APT::Update::Error-Mode=any update
sudo apt-get "${opts[@]}" install -y -- "$@"
