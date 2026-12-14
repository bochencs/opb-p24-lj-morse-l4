# Search log

| Checkpoint | Qualifying gains | Matches | Checker score |
|---|---:|---:|---:|
| Team reference replay | 1 | 15 | 34.375 |
| Reconstructed cap on LJ-1366 | 2 | 14 | 38.750 |
| One cap on LJ-1500 | 3 | 13 | 43.125 |
| Two caps on LJ-1500, final polish | 3 | 13 | 43.125 |

## Search and reconstruction

The initial replay confirmed the seven Lennard–Jones and nine Morse entries. We retained the earlier LJ-1610 configuration, obtained by exchanging sectors of a fivefold decahedral lattice with independently variable radial and axial cuts. It already improved its record by 2.116675. All coordinate inputs came from geometric construction or the team's private reference.

We searched decahedral and Mackay occupations with sector crossovers, patch removal and regrowth, and exchanges of occupied and vacant sites. Whole-cluster, all-pairs binary64 L-BFGS quenches ranked the promising occupations on the accelerators. We also enumerated combinations of facet widths and ridge lengths at fixed axial spans, repaired the atom counts by pruning or filling individual sites, and relaxed the lowest-energy candidates. An independent enumeration recovered the new LJ-1366 basin.

The two new records came from shifting the center of an icosahedral lattice toward one end of a decahedral particle. The five grains adjoining the long axis retain decahedral packing. At the reconstructed end, five triangular faces accommodate an anti-Mackay surface layer. We examined the relaxed bonding by classifying bonds shorter than 1.36 whose two atoms share five neighbors joined in a five-bond ring.

- **LJ-1366** used an offset of five axial spacings. A batch of 48 proposals with random seed 9077 reached energy −9931.059724754 at batch index 8. The cap contains 130 reconstructed sites, 26 on each of five facets. On each facet the sites have labels $(i,j,1)$ with $0\le i,j\le5$ and $i+j\le6$. An 11-coordinated atom joins five lateral chains of six pentagonal bonds to an axial chain of eleven.
- **LJ-1500** first reached −10962.721148866 after polishing a single cap at offset six. Reflecting a second cap across the central plane, with both offsets equal to six, led to −10964.313226215 before the final polish. Seed 6212 reached this configuration at batch index 14 of 48-proposal batches. The final structure has two 11-coordinated junction atoms, twelve axial bonds between them, and five lateral chains of six bonds at each junction.
- **Morse** searches used close-packed stacks, reflected tetrahedra, decahedra, off-center fivefold junctions, single-site moves, surface patches and partial crystal shears. The accelerator search logged 4,481,922 candidate quenches and 1,103,864 discrete occupation trajectories. Candidates can recur. Across all nine sizes the best outcome was a match.

Newton refinement used a binary64 Cartesian Hessian and a high-precision gradient. The decimal output retains the corrections on the checker's $10^{-30}$ grid. For the two new records the final all-coordinate gradient norms were $5.0761\times10^{-14}$ and $6.8580\times10^{-15}$, respectively. The final scores, error bounds and minimum distances are recorded in the certificate. [Energy certificate](Proof.md)

## Rebuild the two new starting geometries

The following self-contained Python 3 program expands the exact lattice occupations. Save it as `seed.py` and run `python3 -B seed.py 1366` or `python3 -B seed.py 1500` to print one Cartesian triple per line. The encoded masks have one bit per geometrically generated site in the indicated order. An independent 95-step relaxation of the generated starts gave −9931.059732997 and −10964.313229105. The submission contains the subsequent polished coordinates.

<details>
<summary>Lattice construction and occupation masks</summary>

```python
import base64
import math
import sys
from itertools import combinations

occupancy = {
    1366: "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAMDj8/l8AAAAAAAAAD4AAHz8/Pjx8wMAAAAAAAAA/ACAH3/+/PHnzx8AAMAHPwDA8PA9gP75559//vlHAAAA/vAHAAAGP94PAED/+c9//vMf8eED8B/+CQAADP64PwAA9D//8z//I/yAHwAA/8N/gg8fGP7zPwEAQP7v//wf4Y8/AADg/wD/E/z4AQPgf/ifAD4f/H//L/7zTwAAAP/P/wl//gASAPyf/wl+fhD/T8D//CfA54P/7//Ff/4JAADg//1f+PMHkADg//xP/D9+fmD4n/+E//N/wOHA8M8/8D+A/wEAZn/+4D/8B/g/xnh44B/+4X/+xwQIAPzhj//gPyAB7Icf//AP/yPNgcMfwB/+8x8pBIAf+PkH/0ACf+DzB3/Af3IAgB+AH/DPPxAC8IHPH/yBZACAH/yAf2AA+AA+f/5ACAAA/OAHYADgwwd+wAAAAPj4AAAAeOABAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA",
    1500: "AAAAAAAAAAAAAAAAAAAAAPj/AwAAAOAD/P8PAAAAAPwA+P//fwAA5wBz3wH6//8XAMDzADC4d0D////lHMDnA8Dg/wD0///COYCfn3MM/h8A/f8v/APADz9+DH5/+PH/438AwP8P/6AA/48f+Qf/D/z4//E/AOD/h39QwP/7/Rj8P/4fMIZ/+MAHmP3j84HfhvO8/00I8LyPDxLs3PP8HPx5/s8QOH88JPD58/Bz4OD8QwicPx4SBs7hYeDg/xACcBxg4JyHAfADABwHAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD/AwAAAHzA//8AAAAA8APg//8DAM4BZt9A////AgA4B2Bw74D+/19mwOcDwOA/QP//L5wD+HxmjP8HQP9/4Qfghx8/Bt8Pj/8f/wMA/h9+UOD/8SN/8D/w+P/xPwDg/+EHBf/v92PwP/4HYviHD3yA2Y/n4dtgnve/CYFzjwcJdu55fg6e858hcP54SHg+h8+Bg/MPIczHIWHgHB6GwT+EABwHGGYOA+AHAMYAAAAAAAAAAAAAAAAAAA==",
}

def seed(n):
    d, limit, pad = (5, 23, 2.6) if n == 1366 else (6, 24, 2.7)

    def vertices(radius, height):
        out = [(0, 0, 1)]
        for k in (0, 1):
            for j in range(5):
                t = (2 * j + k) * math.pi / 5
                out.append((radius * math.cos(t), radius * math.sin(t), (-1)**k * height))
        return out + [(0, 0, -1)]

    v = vertices(math.sqrt(.8), math.sqrt(.2))
    u = vertices(.856, .5)
    sites = {}
    for face in combinations(range(12), 3):
        if any(math.dist(v[a], v[b]) > 1.1 for a, b in combinations(face, 2)):
            continue
        for i in range(limit):
            for j in range(limit - i):
                for k in range(limit - i - j):
                    def point(axes, scale):
                        return tuple(scale * (sum(c * axes[t][s] for c, t in zip((i,j,k), face))
                                              - (d if s == 2 else 0)) for s in range(3))
                    m = point(u, 1.1)
                    if math.hypot(*m) > (.19 * n)**(1/3) + pad:
                        continue
                    key = tuple(round(x * 10000) for x in m)
                    sites.setdefault(key, (m, point(v, 1.083)))
    ordered = [sites[t] for t in sorted(sites)]
    if n == 1366:
        cloud = [q for m, q in ordered]
    else:
        cloud = []
        for sign in (1, -1):
            for m, q in ordered:
                z = sign * m[2]
                if (sign == 1 and z > .001) or (sign == -1 and z <= .001):
                    continue
                w = min(1, max(0, (.55 * math.hypot(*m[:2]) / 1.1 - m[2]/1.1 - d + 1) / 2))
                x, y, z = (a + (b-a) * w for a, b in zip(m, q))
                cloud.append((x, y, sign*z))
    mask = base64.b64decode(occupancy[n])
    points = [q for i, q in enumerate(cloud) if mask[i//8] & (1 << (i%8))]
    if len(points) != n:
        raise ValueError("Unexpected atom count")
    return points

if __name__ == "__main__":
    for row in seed(int(sys.argv[1])):
        print(*row)
```

</details>

## Sources

- D. J. Wales and J. P. K. Doye, “Global Optimization by Basin-Hopping and the Lowest Energy Structures of Lennard-Jones Clusters Containing up to 110 Atoms,” *Journal of Physical Chemistry A* **101**, 5111–5116 (1997). [DOI 10.1021/jp970984n](https://doi.org/10.1021/jp970984n)
- J. P. K. Doye, D. J. Wales and R. S. Berry, “The Effect of the Range of the Potential on the Structures of Clusters,” *Journal of Chemical Physics* **103**, 4234–4249 (1995). [DOI 10.1063/1.470729](https://doi.org/10.1063/1.470729)
- X. Shao, Y. Xiang and W. Cai, “Structural Transition from Icosahedra to Decahedra of Large Lennard-Jones Clusters,” *Journal of Physical Chemistry A* **109**, 5193–5197 (2005). [DOI 10.1021/jp051541j](https://doi.org/10.1021/jp051541j)
- D. J. Wales and colleagues, *The Cambridge Cluster Database*, general reference for cluster minima. [Database overview](https://www-wales.ch.cam.ac.uk/CCD.html)
