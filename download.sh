#!/bin/bash
set -e
: "${CLUSTER_HOST:?Set CLUSTER_HOST}"
: "${CLUSTER_DIR:?Set CLUSTER_DIR}"
ARGS="state/"
echo "Downloading state/ and logs/"
rsync -avh --progress "${CLUSTER_HOST}:${CLUSTER_DIR}/state/" state/
rsync -avh --progress "${CLUSTER_HOST}:${CLUSTER_DIR}/logs/" logs/
if [ "${1:-}" = "--outputs" ]; then
  rsync -avh --progress "${CLUSTER_HOST}:${CLUSTER_DIR}/output/" output/
fi
