# Coordinate and energy certificate

The submitted file contains 9,952 atoms in 16 clusters. Its SHA-256 is `5e0e63981d5cf6bdb62096a21608d2f1392e1b06149e0c9c691c72aa5a46c324`. The unmodified checker used records version `674047e2f51d` and reports a valid L4 result. Each witness gives an upper bound on the corresponding global minimum. Global optimality remains open. [Coordinates](submission/clusters.json) · [Checker verdict](trace/checker_verdict.json)

## Comparison with the records

Let $r$ denote the supplied record and $U$ the printed upper energy rounded outward by another $10^{-9}$ to allow for the checker's nine-decimal display. The exact energy obeys $E\le U$. In each row the certified improvement $r-U$ exceeds the target 0.05.

| Instance | Conservative $U$ | $r-U$ | Target | Full gradient norm | Minimum pair distance |
|---|---:|---:|---:|---:|---:|
| LJ-1366 | -9931.059733049 | 0.583285049 | 0.05 | 5.0761E-14 | 1.070681588 |
| LJ-1500 | -10964.313229135 | 1.728201135 | 0.05 | 6.8580E-15 | 1.070821207 |
| LJ-1610 | -11816.185207193 | 2.116675193 | 0.05 | 3.2016E-20 | 1.078055769 |

## All-pairs evaluation

For submitted atom $i$, the checker scales each coordinate by $10^{30}$ and rounds to the nearest integer with ties to even. If $q_i$ is that integer triple, the squared separation it scores is

$$
s_{ij}=10^{-60}\sum_{k=1}^3(q_{ik}-q_{jk})^2 .
$$

The checker computes the numerator in exact integer arithmetic for every pair. For Lennard–Jones clusters it evaluates $4(s_{ij}^{-6}-s_{ij}^{-3})$ in binary64, sums the terms with `math.fsum`, and adds its error bound to the sum. For Morse clusters it evaluates $b_{ij}(b_{ij}-2)$ at 50-digit precision, with $b_{ij}=\exp(14(1-\sqrt{s_{ij}}))$, and adds the corresponding decimal error bound. All 5,737,360 pairs contribute.

The independent verifier evaluates the energy and the gradient at 50-digit precision. For a pair with displacement $x_i-x_j$ it adds $f(s_{ij})(x_i-x_j)$ to the gradient at $i$ and subtracts the same vector at $j$. The factors are

$$
f_{\rm LJ}(s)=24s^{-4}(1-2s^{-3}),\qquad
f_{\rm M14}(s)=28b(1-b)/\sqrt{s}.
$$

Across all 16 witnesses the smallest pair distance is 0.989931721355, at M14-211. The checker rejects distances below 0.01. The largest full gradient norm is $5.077\times10^{-14}$ rounded upward, at LJ-1366. The comparison uses the Euclidean norm of all $3N$ gradient components.

## Complete instance comparison

All rows use `beat_tol = 0.001`, `match_tol = 0.001`, and `target_gain = 0.05`. Energies below are the upper endpoints printed by the checker.

| Instance | Record | Upper energy | Absolute error bound | Result |
|---|---:|---:|---:|---|
| LJ-974 | -6928.630525 | -6928.630525499 | 4.000e-11 | match |
| LJ-991 | -7058.822572 | -7058.822571590 | 4.075e-11 | match |
| LJ-1100 | -7891.157531 | -7891.157531114 | 4.556e-11 | match |
| LJ-1200 | -8653.184492 | -8653.184491741 | 4.996e-11 | match |
| LJ-1366 | -9930.476448 | -9931.059733050 | 5.733e-11 | beat |
| LJ-1500 | -10962.585028 | -10964.313229136 | 6.330e-11 | beat |
| LJ-1610 | -11814.068532 | -11816.185207194 | 6.822e-11 | beat |
| M14-60 | -244.579066 | -244.579065959 | 2.504e-37 | match |
| M14-73 | -307.421094 | -307.421093665 | 3.551e-37 | match |
| M14-80 | -340.811371 | -340.811370661 | 4.183e-37 | match |
| M14-100 | -439.070547 | -439.070547347 | 6.268e-37 | match |
| M14-120 | -537.385657 | -537.385657433 | 8.753e-37 | match |
| M14-147 | -672.911144 | -672.911144215 | 1.275e-36 | match |
| M14-180 | -842.211779 | -842.211778972 | 1.864e-36 | match |
| M14-211 | -1000.776501 | -1000.776500738 | 2.516e-36 | match |
| M14-240 | -1150.031161 | -1150.031160576 | 3.213e-36 | match |

The three qualifying gains receive 100 each and the thirteen matches receive 30 each. Their weighted mean is $(3\cdot100+13\cdot30)/16=43.125$. Under the task statement's points conversion, $20+8(43.125-30)/7=35$. [Unmodified checker output](check_output.txt)
