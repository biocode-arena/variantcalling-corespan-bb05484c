#!/bin/sh
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
[ -x "$here/build/corespan" ] || "$here/build.sh" >&2
exec "$here/build/corespan" "$@"
