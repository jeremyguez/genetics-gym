#!/usr/bin/env bash
# The genetics-gym working tree of the manuscript (payload/gg_src.tar.gz), used through PYTHONPATH with ~/venv.
set -euo pipefail
source "$ROOT/code/env.sh"
if [ ! -d "$ROOT/genetics-gym/src" ]; then
  mkdir -p "$ROOT/genetics-gym"
  tar xzf "$P/gg_src.tar.gz" -C "$ROOT/genetics-gym"
fi
$PY - <<PYEOF
import geneticsgym, numpy, polars, scipy, sklearn
print(geneticsgym.__file__, "polars", polars.__version__, "numpy", numpy.__version__, "sklearn", sklearn.__version__)
assert geneticsgym.__file__.startswith("$ROOT/genetics-gym/src"), geneticsgym.__file__
from geneticsgym import config
print("DATA_VERSION", config.DATA_VERSION)
PYEOF
$GG --help > /dev/null
nproc; free -g | sed -n 2p; df -h "$ROOT" | tail -1
