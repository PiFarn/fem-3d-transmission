#!/usr/bin/env bash
set -e

BUILD_DIR="./build"
MESH_DIR="mesh/"

if [[ ! -x "${BUILD_DIR}/analytical_validation" || ! -x "${BUILD_DIR}/flux_transmission" ]]; then
    echo "Error: executables not found in ${BUILD_DIR}. Please build with CMake first."
    exit 1
fi

for gz in "${MESH_DIR}"/geometrie*/*_0025.mesh.gz; do
    [ -f "$gz" ] && [ ! -f "${gz%.gz}" ] && gunzip -kf "$gz"
done

echo "========================================================"
echo "  Part 1: Analytical Validation (f = 1, L2/H1 Errors)"
echo "========================================================"

for size in 01 005 0025; do
    echo -e "\n--- Mesh size: ${size} ---"
    "${BUILD_DIR}/analytical_validation" -s "${size}" -d "${MESH_DIR}"
done

echo -e "\n========================================================"
echo "  Part 2: Outward Normals & Flux Transmission (f = n.g)"
echo "========================================================"

for size in 01 005 0025; do
    echo -e "\n########################################################"
    echo "  Mesh size: ${size}"
    echo "########################################################"
    for geo in 1 2 3; do
        echo -e "\n--- Geometry ${geo} ---"
        "${BUILD_DIR}/flux_transmission" -s "${size}" -g "${geo}" -d "${MESH_DIR}"
    done
done
