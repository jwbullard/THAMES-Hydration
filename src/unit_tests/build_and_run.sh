#!/bin/bash
# Compile and run the standalone rate-law unit tests.
# Each test has zero external dependencies beyond its target sources
# and PhysicalConstants.h.
set -e
cd "$(dirname "$0")"

echo "=== test_nucleation_rate ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_nucleation_rate \
    test_nucleation_rate.cc ../thameslib/NucleationRate.cc
./test_nucleation_rate

echo ""
echo "=== test_saturating_rate ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_saturating_rate \
    test_saturating_rate.cc ../thameslib/SaturatingRate.cc
./test_saturating_rate

echo ""
echo "=== test_jmak_growth ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_jmak_growth \
    test_jmak_growth.cc ../thameslib/JMAKGrowth.cc
./test_jmak_growth

echo ""
echo "=== test_transport_stats ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_transport_stats \
    test_transport_stats.cc ../thameslib/TransportStats.cc
./test_transport_stats

echo ""
echo "=== test_percolation ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_percolation \
    test_percolation.cc ../thameslib/Percolation.cc
./test_percolation

echo ""
echo "=== test_distance_transform ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_distance_transform \
    test_distance_transform.cc ../thameslib/DistanceTransform.cc
./test_distance_transform

echo ""
echo "=== test_homogenization ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_homogenization \
    test_homogenization.cc ../thameslib/Homogenization.cc
./test_homogenization

echo ""
echo "=== test_transport_correction ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_transport_correction \
    test_transport_correction.cc ../thameslib/TransportCorrection.cc
./test_transport_correction

echo ""
echo "=== test_gel_densification ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_gel_densification \
    test_gel_densification.cc
./test_gel_densification

echo ""
echo "=== test_sum_tree ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_sum_tree \
    test_sum_tree.cc
./test_sum_tree

echo ""
echo "=== test_kinetic_timestep_limit ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_kinetic_timestep_limit \
    test_kinetic_timestep_limit.cc
./test_kinetic_timestep_limit

echo ""
echo "=== test_kinetic_area ==="
clang++ -std=c++17 -O2 -Wall \
    -I../thameslib \
    -o test_kinetic_area \
    test_kinetic_area.cc
./test_kinetic_area
