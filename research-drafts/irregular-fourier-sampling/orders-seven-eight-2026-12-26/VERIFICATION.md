# Verification receipt — 26 December 2026 UTC

Fresh checks ran from exact supplied source, loaded in memory because the execution environment is read-only. No files in the source were edited. Results below distinguish exact arithmetic assertions from numerical diagnostics in the original scripts. No new full C++ GMP/OpenMP or native FLINT/Arb replay was performed; the C++ and FLINT/Arb inputs are supplied verbatim. No full specialist proof audit, new Lean replay, or new PDF build.

## odd_splits.py — exit 0

```text
3 3 0 positive
5 9 3 positive
7 19 8 positive
```

## ninth_split.py — exit 0

```text
0 168 positive
1 187 positive
2 206 positive
3 225 positive
4 244 positive
5 263 positive
6 282 positive
7 301 positive
8 320 positive
9 339 positive
10 358 positive
11 377 positive
12 396 positive
13 415 positive
14 434 positive
15 453 positive
```

## conditioning_check.py — exit 0

```text
paired-site limit, worst relative error 4.41086e-30
scaled log-profile errors 0.2433259 0.249039 0.2505103 0.2508809
s 0.08 quartic coefficient estimate 0.008314634017
s 0.02 quartic coefficient estimate 0.008301645031
s 0.005 quartic coefficient estimate 0.008300835228
order 8 log errors plain / tilted, scaled next ratio 0.0050376628 6.5687459e-5 0.00854254
order 12 log errors plain / tilted, scaled next ratio 0.0030960726 -0.0002017921 0.0028443635
order 16 log errors plain / tilted, scaled next ratio 0.002491014 -0.00019816525 0.0012434922
order 24 log errors plain / tilted, scaled next ratio 0.0011325521 -0.00024133692 0.00024931439
order 32 log errors plain / tilted, scaled next ratio 0.001157724 -0.00017250813 7.0228832e-5
```

## aperture_check.py — exit 0

```text
candidate 8.98681891581812835061576
3 1 1 1 0.217233628211
4 3 2 1 3.93458100745e-132
5 3 2 2 0.0945193281429
6 6 3 3 0.0685429742634
7 6 3 3 0.0834844199432
8 10 4 4 0.0779208589037
9 10 4 4 0.0824134080884
10 15 5 5 0.0783039448285
11 15 5 5 0.081709721345
12 21 6 6 0.0788438445081
13 21 6 6 0.0812889050347
14 28 7 7 0.0791719962551
15 28 7 7 0.0810163364976
gap 2 0.18309244797049 3.3881e-22
gap 3 0.018006649510994 3.3881e-23
gap 4 0.0017976933597791 3.3881e-24
gap 6 1.7973670783366e-5 3.3881e-26
gap 8 1.7973638161153e-7 3.3881e-28
gap 10 1.7973637834931e-9 3.3881e-30
```

## interlacing_check.py — exit 0

```text
order 3 times [4, 5, 6] absolute error 2.05462e-17
order 4 times [4, 5, 6] absolute error 4.97208e-20
order 5 times [4, 4, 6] absolute error 2.08952e-29
```

## seven_bounds.py — exit 0

```text
Order-seven rational interpolation, moment, and root checks passed
```

## one-outlier/odd_bounds.py — exit 0

```text
m=4 floor(2^16 b_m)=551909 radius=250/1000
m=5 floor(2^16 b_m)=625508 radius=195/1000
m=6 floor(2^16 b_m)=699197 radius=136/1000
m=7 floor(2^16 b_m)=772682 radius=95/1000
m=8 floor(2^16 b_m)=845871 radius=66/1000
All root, derivative, and fixed-point allowances passed
```

## order-eight/eight_bounds.py — exit 0

```text
Integer inverse matrix, mixed interpolation budget, shape factors and root checked.
14 largest shape error 0.003787603851352567
```

## endpoint-tests/endpoint_bounds.py — exit 0

```text
The endpoint rational bounds passed.
```
