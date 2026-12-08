#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
enzfit fit examples/demo/two_batch_rates.tsv --svg examples/demo/two_batch_fit.svg > examples/demo/two_batch_fit.txt
enzfit fit examples/demo/two_batch_rates.tsv --json > examples/demo/two_batch_fit.json
