#!/bin/bash
# B1.3b | From the project root on Apple Silicon with .venv-maavara (Python 3.12).
# Build the same tree criterion twice, without changing the installed package.
set -euo pipefail
python="$PWD/.venv-maavara/bin/python"
work=$(mktemp -d)
echo "Isolated builds: $work"
"$python" -B -c 'import sklearn; assert sklearn.__version__ == "1.4.2"'
"$python" -m pip install --target "$work/build" --no-cache-dir Cython==3.0.10
curl -fsSL https://raw.githubusercontent.com/scikit-learn/scikit-learn/1.4.2/sklearn/tree/_criterion.pyx -o "$work/_criterion.pyx"

(
  cd "$work"
  echo "370a14021481028bd23b7dc3483e2114a5eb09563ef48e64da979347f37816dc  _criterion.pyx" | shasum -a 256 -c -
  cp -R "$("$python" -c 'import sklearn; print(sklearn.__path__[0])')" sklearn
  cp _criterion.pyx sklearn/tree/
  PYTHONPATH="$work/build" "$python" -m cython -3 -X boundscheck=False -X wraparound=False -X cdivision=True sklearn/tree/_criterion.pyx
  extension=$("$python" -c 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX"))')
  for mode in off on; do
    mkdir "$mode"
    cp -R sklearn "$mode/"
    clang -O3 -ffp-contract="$mode" -bundle -undefined dynamic_lookup \
      -I"$("$python" -c 'import sysconfig; print(sysconfig.get_path("include"))')" \
      -I"$("$python" -c 'import numpy; print(numpy.get_include())')" \
      sklearn/tree/_criterion.c -o "$mode/sklearn/tree/_criterion$extension"
  done
)

# Gate 4 needs only the build, with no continental predictions.
if [[ ${1:-} == --build-only ]]; then
  echo "Non-contracted build: $work/off"
  exit 0
fi

# Control panel includes every large river. Replay both processes nationally.
PYTHONPATH="$work/on" "$python" -Bu scripts/B1_metabolism_prediction_and_validation/01ab_replication_probe.py GPP --panel
for process in GPP ER; do
  PYTHONPATH="$work/off" "$python" -Bu scripts/B1_metabolism_prediction_and_validation/01ab_replication_probe.py "$process"
done
