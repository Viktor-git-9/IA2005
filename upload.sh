#!/bin/bash
set -e
: "${CLUSTER_HOST:?Set CLUSTER_HOST}"
: "${CLUSTER_DIR:?Set CLUSTER_DIR}"
# Default example: CLUSTER_HOST=user@cluster.example CLUSTER_DIR=/cluster/project/IA2005
rsync -avh --progress \
  --exclude='heterogeneity/' \
  --exclude='output/' --exclude='cases/' --exclude='logs/' --exclude='state/' \
  scripts/ config.json runCombos.sh submit_all.sh \
  Numerics_with_Fortran/*.f90 Numerics_with_Fortran/*.f \
  Numerics_with_Fortran/makefile Numerics_with_Fortran/makefile.depend \
  Numerics_with_Fortran/executable \
  "${CLUSTER_HOST}:${CLUSTER_DIR}/"
