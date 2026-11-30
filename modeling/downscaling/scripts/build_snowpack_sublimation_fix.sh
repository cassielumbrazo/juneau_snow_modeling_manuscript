#!/usr/bin/env bash
# Build the single-function SNOWPACK 3.7.0 backport into a caller-selected directory.
set -euo pipefail
install_root="${SNOWPACK_INSTALL_ROOT:-/home/cassie/programs/snowpack/usr}"
output_dir="${1:?Usage: build_snowpack_sublimation_fix.sh OUTPUT_DIRECTORY}"
mkdir -p "$output_dir"
output_dir="$(cd "$output_dir" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
source_file="$work/VapourTransport.cc"
curl -fLsS --retry 2 \
  'https://gitlabext.wsl.ch/snow-models/snowpack/-/raw/Snowpack-3.7.0/snowpack/snowpackCore/VapourTransport.cc' \
  -o "$source_file"
printf '%s  %s\n' 75e7d584e8a4cb016e177ec1a82700d9d9ad97503f72f1615c65e760e19e8faa "$source_file" \
  | sha256sum --check --status
python3 - "$source_file" "$work/LastSnowLayer.cc" <<'PY'
from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text()
start = source.index('void VapourTransport::LayerToLayer(')
stop = source.index('\n/**', start)
function = source[start:stop]
after_sublimation = '\tcompSurfaceSublimation(Mdata, ql, Xdata, Sdata);\n'
# Guard the nE-1 access using the same condition as upstream SLF master.
guard = ('\n\t// Sublimation can remove the last snow element on a soil-free column.\n'
         '\tif (!useSoilLayers && Xdata.getNumberOfNodes() == Xdata.SoilNode+1) return;\n')
function = function.replace(after_sublimation, after_sublimation + guard, 1)
includes = source[:source.index('//Eigen,')]
Path(sys.argv[2]).write_text(includes + 'using namespace std;\nusing namespace mio;\n\n' + function)
PY
library="$output_dir/liblast_snow_layer.so"
g++ -std=c++17 -O2 -DNDEBUG -fPIC -shared -I"$install_root/include" "$work/LastSnowLayer.cc" \
  -L"$install_root/lib" -Wl,-rpath,"$install_root/lib" -lsnowpack -lmeteoio -o "$library"
printf '%s\n' "$library"
