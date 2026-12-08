#!/usr/bin/env bash

# FORT_FMT_RECL=512: wide standard output for the summary tables of the toy
# (needed with Intel and LLVM flang, which cut output lines at about 80 characters; harmless with gfortran)
export FORT_FMT_RECL=512


# Unstable test #1:
./bin/aerobulk_toy.x 1> test_s_1.out <<EOF
10.
2.
22.
20.
12.
5.
EOF

# Unstable test #2:
./bin/aerobulk_toy.x 1> test_s_2.out <<EOF
10.
2.
22.
15.
9.
10.
EOF

# Stable test #1:
./bin/aerobulk_toy.x 1> test_u_1.out <<EOF
10.
2.
22.
25.
17.
5.
EOF

# Stable test #2:
./bin/aerobulk_toy.x 1> test_u_2.out <<EOF
10.
2.
2.
10.
7.
2.
EOF
