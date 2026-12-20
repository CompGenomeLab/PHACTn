#!/usr/bin/env bash
# Run from the environment that provides ModelGenerator's mgen command.
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config="$script_dir/Clinvar_300M_zeroshot_Diff.yaml"
export GENBIO_DATA_DIR="${GENBIO_DATA_DIR:-$PWD/genbio_data}"

# Resolve paths in a temporary copy so the tracked YAML stays portable.
python - "$config" "$@" <<'PY'
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

parser = argparse.ArgumentParser(
    prog="run_aidodna.sh",
    description="Run AIDO.DNA 300M Diff scoring on a ClinvarRetrieve table.",
)
parser.add_argument("--input", type=Path, help="Input TSV (default: CG.tsv under the configured data directory)")
parser.add_argument("--fasta", type=Path, help="Reference FASTA (default: hg38.fa under the configured data directory)")
parser.add_argument("--output-dir", type=Path, help="Prediction directory (default: output_logs_CG)")
args = parser.parse_args(sys.argv[2:])

if not shutil.which("mgen"):
    parser.error("mgen is missing from PATH. Activate your ModelGenerator environment.")
import yaml

with Path(sys.argv[1]).open() as handle:
    config = yaml.safe_load(handle)
data = config["data"]["init_args"]
writer = config["trainer"]["callbacks"][0]["dict_kwargs"]
root = Path(os.environ["GENBIO_DATA_DIR"]).expanduser().resolve()
os.environ["GENBIO_DATA_DIR"] = str(root)
variants = args.input or root / data["test_split_files"][0]
reference = args.fasta or root / data["reference_file"]
output = args.output_dir or Path(writer["output_dir"])

for path in (variants, reference):
    if not path.is_file():
        parser.error(f"Missing input file: {path}")
if any(output.glob("test_predictions*.tsv")):
    print(f"Warning: {output} contains earlier predictions. Use a fresh --output-dir to avoid mixing runs.",
          file=sys.stderr)

data["test_split_files"] = [str(variants.resolve())]
data["reference_file"] = str(reference.resolve())
writer["output_dir"] = str(output.resolve())
with tempfile.TemporaryDirectory() as work:
    resolved = Path(work) / "aido.yaml"
    resolved.write_text(yaml.safe_dump(config, sort_keys=False))
    result = subprocess.run(["mgen", "test", "--config", str(resolved)])
    sys.exit(result.returncode)
PY
