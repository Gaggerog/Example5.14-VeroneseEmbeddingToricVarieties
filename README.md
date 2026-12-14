# Induced lex orders on dilations of an 8-point polytope

`verify-example.m2` is a Macaulay2 script that checks, by an algebraic computation, a claim about the
lattice polytope

    P = conv{ (0,0,0), (0,0,1), (1,0,2), (1,1,0), (1,1,1), (1,2,1), (1,3,1), (2,1,0) } ⊂ R^3

P is simplicial with six vertices, its interior lattice points are (1,1,1) and (1,2,1), and its normalized
volume is 15. The eight points above are all the lattice points of P.

The folder contains three scripts:

| file | what it does | running time |
|---|---|---|
| `verify-example.m2` | checks the Claim below: no order of P **induces** a unimodular and lex-VD placing triangulation of 2P | 40 s (c = 1), 85 min (c = 2) |
| `verify_lex_order_2P.m2` | checks an order of the 34 points of 2P, **not induced** from P, whose placing triangulation is unimodular and lex-VD | under 1 s |
| `lexsearch_arbitrary_order.py` | the randomized search that found that order | time limit chosen by the user |

Together they show that a lex order on 2P that induces a unimodular and lex-VD triangulation exists, but it cannot be found among the orders induced from P.

## The Claim

> Exactly 96 of the 8! = 40320 orders of the lattice points of P are **good** for c = 1, and **no** order
> of P induces a good placing triangulation T_c of cP for c = 2.

Here **good** means that the placing triangulation is unimodular and lex-VD (see the conventions below).

| c | lattice points of cP | orders tested | in_lex squarefree | good |
|---|---|---|---|---|
| 1 | 8  | 40320 | 396 | **96** |
| 2 | 34 | 40320 | 88  | **0**  |

## Conventions

- An order of the points is written v_0 > v_1 > ... > v_m, from the largest to the smallest. The variable
  x_0 is the largest point. The placing triangulation places the **smallest** point first.
- **Induced order on cP.** Given an order of the points of P, each lattice point u of cP is written as
  u = Σ a_i v_i with a_i ≥ 0 and Σ a_i = c, choosing the lexicographically smallest exponent vector
  (a_0, ..., a_m). The points of cP are then ordered lexicographically by these vectors.
- **Lex-VD.** A simplicial complex is lex-VD if it is vertex decomposable when the **largest** remaining
  vertex is always the one that is shed. Cone steps are allowed.
- **Good** means unimodular and lex-VD.

## Requirements

- Macaulay2 (tested with version 1.26.06), no extra packages, for the two `.m2` scripts.
- Python 3, standard library only, for `lexsearch_arbitrary_order.py`.

## Usage

Load the file in Macaulay2 and call `runClaim` with the dilation factor c:

```
load "verify-example.m2"
runClaim 1        -- about 40 seconds
runClaim 2        -- about 85 minutes
```

From a terminal:

```
M2 --silent -q -e 'load "verify-example.m2"; runClaim 2; exit 0' > c2.log
```

`runClaim c` checks all 8! orders of P. It prints, in this order:

1. a progress line every 1000 orders, with the cpu time so far, for example
   `[9.3 s] tested 9000, squarefree 396, good 96`;
2. at the end, the list of good orders, each written from the largest point to the smallest, or
   `No good orders.` if there are none;
3. a final summary with the totals and the cpu time.

For c = 1 the output looks like this (shortened):

```
[1.41 s] tested 1000, squarefree 252, good 60
[2.46 s] tested 2000, squarefree 324, good 96
[3.57 s] tested 3000, squarefree 396, good 96
...
[39.8 s] tested 40000, squarefree 396, good 96
Good orders (largest first):
  1: {{1, 3, 1}, {0, 0, 0}, {0, 0, 1}, {1, 2, 1}, {1, 0, 2}, {2, 1, 0}, {1, 1, 0}, {1, 1, 1}}
  ...
  96: {{1, 3, 1}, {1, 2, 1}, {0, 0, 0}, {1, 1, 1}, {1, 1, 0}, {2, 1, 0}, {1, 0, 2}, {0, 0, 1}}
c=1: tested 40320, in_lex squarefree (T_c unimodular) 396, good (unimodular + lex-VD) 96, cpu time 40.2 s
```

The counters stop growing after about 3000 orders. This is expected: `permutations n` lists the orders
lexicographically by the indices of the points in `P`, so the first 5040 orders all have
`P#0 = (1,3,1)` as largest point. All 396 squarefree orders, and so all 96 good ones, have (1,3,1) as
largest point; the good ones have (0,0,0) or (1,2,1) as second point.

### Verifying the Claim

- **c = 1.** `runClaim 1` must end with

      c=1: tested 40320, in_lex squarefree (T_c unimodular) 396, good (unimodular + lex-VD) 96, cpu time ... s

- **c = 2.** `runClaim 2` must end with

      c=2: tested 40320, in_lex squarefree (T_c unimodular) 88, good (unimodular + lex-VD) 0, cpu time ... s

The Claim holds if all 40320 orders are tested and the numbers of good orders are 96 and 0.

## How the code works

For each order of P the script computes the lex initial ideal of the toric ideal of cP and reads the
placing triangulation T_c off it. This uses Sturmfels' correspondence (*Gröbner Bases and Convex
Polytopes*, Ch. 8): the Stanley-Reisner complex of in_lex(I_cP) is the placing triangulation T_c, and
in_lex(I_cP) is squarefree if and only if T_c is unimodular.

### 1. Lattice points of cP

```
pts := sort unique apply(compositions(n, c), m -> sum(n, i -> m#i * P#i));
```

`compositions(n, c)` lists all vectors m = (m_0, ..., m_{n-1}) of non-negative integers with sum c.
Each one gives the point Σ m_i p_i of cP, where p_i = `P#i` is the i-th lattice point of P. `unique` removes the points obtained in more than one way, and
`sort` fixes their order.

Sums of c points of P give **all** lattice points of cP only because P is normal (IDP). Here this holds
because P has a unimodular triangulation, and a unimodular triangulation (or covering) implies IDP: if
p ∈ cΔ for a unimodular simplex Δ = conv(w_0, ..., w_d), the coefficients of p - c w_0 in the lattice
basis w_1 - w_0, ..., w_d - w_0 are integers, so p is a sum of c vertices of Δ. The run with c = 1
certifies the unimodular triangulation: one squarefree in_lex(I_P) is enough, and there are 396.

### 2. Toric ideal of cP

```
I0 := ker map(S, R0, apply(pts, p -> S_0 * S_1^(p#0) * S_2^(p#1) * S_3^(p#2)));
```

The toric ideal is the kernel of the map y_i ↦ t·a^{p_1} b^{p_2} z^{p_3} that sends each variable to the
monomial of its point. A binomial y^α - y^β is in the kernel exactly when Σ α_i (p_i, 1) = Σ β_i (p_i, 1),
that is, when both sides use the same number of points with the same sum. The extra variable t records
the height 1 of each point: without it, the point (0,0,0) would map to 1 and the ideal would not be
homogeneous. The toric ideal is computed once, in a fixed variable order. For each order of P only the
lex Gröbner basis changes.

### 3. Induced order (`induced`)

For each lattice point u of cP, `induced` looks at all ways of writing u as Σ m_i o_i and keeps the
lex-smallest m. The comparison uses the integer

    key = m_0 (c+1)^{n-1} + m_1 (c+1)^{n-2} + ... + m_{n-1}

that is, m written in base c+1. Every m_i is at most c, so comparing keys as integers is the same as
comparing the vectors m lexicographically. The points are returned sorted by decreasing key, so the
first point of the list is the largest one and becomes the variable x_0.

The lex-smallest way of writing u is the standard monomial of its fiber with respect to in_lex(I_P), so
the induced order compares the points of cP through their normal forms modulo the lex Gröbner basis of
I_P.

### 4. Main loop

```
for p in permutations n do (
    o := apply(p, i -> P#i);
    ...
```

`permutations n` lists all 8! permutations of {0, ..., 7}, and each one is turned into an order `o` of
the points of P. For each order the script:

1. computes the induced order `ord` on cP;
2. renames the variables so that the point `ord#i` is the variable x_i of the lex ring `R`, with
   x_0 > x_1 > ...;
3. computes `J = in_lex(I_cP)`;
4. tests whether `J` is squarefree, which means that T_c is unimodular;
5. if it is, computes the facets of T_c and tests whether T_c is lex-VD.

### 5. Facets of T_c

```
facetsList := apply(flatten entries gens dual J, mon ->
    select(N, i -> (flatten exponents mon)#i == 0));
```

A squarefree monomial ideal is the Stanley-Reisner ideal of a complex Δ, and

    I_Δ = ∩_{F facet of Δ} (x_i : i ∉ F).

So the minimal primes of J are generated by the variables **outside** a facet. The Alexander dual
`dual J` has one generator for each minimal prime: the product of its variables. For each generator,
`select(... == 0)` keeps the indices whose exponent is 0, that is, the complement of the minimal prime,
which is a facet. Each facet is a list of variable indices.

For example, for the boundary of a square on the vertices 0, 1, 2, 3, J = (x_0 x_2, x_1 x_3). The Alexander
dual is (x_0 x_1, x_1 x_2, x_0 x_3, x_2 x_3), and the complements give the facets {2,3}, {0,3}, {1,2}, {0,1}.

### 6. Lex vertex decomposability (`lexVD`)

`lexVD F` takes the list of facets F of a complex and works recursively:

- A complex with at most one facet is a simplex (or empty), so it is VD.
- `v := min flatten F` is the smallest index present, that is, the **largest** vertex still in the
  complex. This is the only vertex that is tried, which is what makes the test lex.
- `lk` contains the facets of the link of v: the facets containing v, with v removed.
- `dl` contains the facets not containing v.
- If `dl` is empty, every facet contains v and the complex is a cone over the link (cone step). It is
  VD if and only if the link is VD.
- Otherwise three conditions must hold:
  1. **Shedding check:** every facet of the link is contained in some facet of `dl`. Equivalently, no face
     of the link is a facet of the deletion (Björner-Wachs). When this holds, `dl` is exactly the list of
     facets of the deletion of v.
  2. the link is lex-VD;
  3. the deletion `dl` is lex-VD.

`and` is evaluated left to right and stops at the first false condition, so `lexVD dl` is only called
after the shedding check has passed. Results are memoized in `memo`, which is reset for each order.

## A non-induced order of 2P works (`verify_lex_order_2P.m2`)

Although no order of P induces a good placing triangulation of 2P, there **is** an order of the 34 lattice
points of 2P whose placing triangulation is unimodular and lex-VD. This order is not induced from any order
of P: if it were, it would be one of the 40320 induced orders, and `runClaim 2` shows that none of them is
good. Consequently in_lex(I_2P) is squarefree for this order, and its Stanley-Reisner complex is vertex
decomposable with the lex shedding order. So I_2P is geometrically vertex decomposable.

### The order

From the largest variable x_0 to the smallest x_33 (coordinates of the points of 2P):

```
x_0  (2,6,2)   x_1  (2,5,2)   x_2  (3,4,1)   x_3  (2,4,1)   x_4  (1,3,1)   x_5  (1,3,2)
x_6  (2,3,3)   x_7  (2,4,2)   x_8  (2,3,1)   x_9  (1,2,1)   x_10 (1,2,2)   x_11 (2,3,2)
x_12 (3,3,1)   x_13 (2,2,3)   x_14 (2,2,2)   x_15 (2,2,1)   x_16 (2,2,0)   x_17 (1,1,2)
x_18 (1,1,1)   x_19 (1,1,0)   x_20 (3,2,1)   x_21 (3,2,0)   x_22 (4,2,0)   x_23 (3,1,2)
x_24 (2,0,4)   x_25 (0,0,0)   x_26 (2,1,0)   x_27 (2,1,1)   x_28 (1,0,3)   x_29 (2,1,2)
x_30 (0,0,1)   x_31 (0,0,2)   x_32 (1,0,2)   x_33 (2,1,3)
```

In the script, each variable x_i is sent to t·a^{p_1} b^{p_2} c^{p_3}, where (p_1, p_2, p_3) is its point,
so the toric ideal is computed exactly as in `verify-example.m2`, directly in the lex ring with this order.

### How the order was found

The order was found with a **randomized search in Python**, `lexsearch_arbitrary_order.py` (Python 3,
standard library only). It is a randomized depth-first search over arbitrary orders of the lattice points
of cP, not only induced ones. It builds the placing triangulation one point at a time, smallest point
first, so that the last point placed is the largest variable. A branch is dropped as soon as

- a new simplex is not unimodular,
- the link of the new point is not lex-VD, or
- a point that has not been placed yet already lies inside the current convex hull.

The search is not exhaustive: it can find an order, but it cannot prove that none exists.

```
python3 lexsearch_arbitrary_order.py c seed seconds mode
```

- `c`: dilation factor;
- `seed`: random seed;
- `seconds`: time limit;
- `mode`: 0 = random branching, 1 = prefer points that add few simplices.

For example `python3 lexsearch_arbitrary_order.py 2 <seed> 150 0`. If an order is found, the script prints
it as `FOUND order (smallest first, i.e. order of placement)`: the list goes from the smallest point to the
largest, so x_0 is the **last** point of the list. Otherwise it prints `not found (best depth ... of 34)`,
the largest number of points it managed to place.

Most runs for c = 2 end without finding an order. In the original runs, one of eight 150-second runs found
the order above; the seed of that run was not recorded. For c = 1 the search finds a good order almost
immediately (`python3 lexsearch_arbitrary_order.py 1 0 10 0`).

The polytope P itself was found with a different program, the **random search mode of the C++ program
`dil.cpp`** (in the original `cex8_experiments` folder, not included here). It samples random lattice
polytopes and reports those that have a good order but no order inducing a good placing triangulation T_c.

### What the script checks

```
M2 --script verify_lex_order_2P.m2
```

Expected output:

```
true
15
true
(120, 30)
true
```

1. `true`: the 34 points of the order are exactly the lattice points of 2P, that is, all sums of two
   lattice points of P (P is normal, see above).
2. `15`: the degree of the toric ideal I_P of P, that is, of K[P]. The degree of K[P] is the
   normalized volume of P, so Vol(P) = 15. The normalized volume is d! times the Euclidean volume
   (here 3! · 5/2 = 15), so that a unimodular simplex has volume 1. The same value is given by
   `latticeVolume` in the Macaulay2 package `Polyhedra`.
3. `true`: in_lex(I_2P) is squarefree (`J == radical J`), so the placing triangulation is unimodular.
4. `(120, 30)`: in_lex(I_2P) has degree 120 and codimension 30. These are sanity checks: both values
   are known in advance, and a wrong or missing point would change them. in_lex(I_2P) and I_2P have the
   same Hilbert function, and the squarefree in_lex(I_2P) is the Stanley-Reisner ideal of the placing
   triangulation T.
   - **Degree 120.** Dilating a 3-dimensional polytope by 2 multiplies its volume by 2³, so the
     normalized volume of 2P is 2³ · Vol(P) = 8 · 15 = 120 (using line 2), and this is the degree of
     K[2P]. The degree of a Stanley-Reisner ring is its number of facets, so T has 120 tetrahedra. They
     cover a volume of 120, so each has normalized volume 1, which confirms again that T is unimodular.
     Note that 120 is the number of minimal primes of in_lex(I_2P), one for each tetrahedron, not its
     number of minimal generators (396, one for each minimal non-face of T).
   - **Codimension 30.** K[2P] has dimension 3 + 1 = 4 (the cone over a 3-dimensional polytope), and there
     are 34 variables, so the codimension is 34 - 4 = 30. So the facets of T are tetrahedra.
5. `true`: the Stanley-Reisner complex of in_lex(I_2P), that is, the placing triangulation, is lex-VD.
   The facets and the `lexVD` function are the same as in `verify-example.m2`.

## What is not covered

- The Claim is about **induced** orders only. Orders of cP that do not come from an order of P, and
  term orders other than lex, are not covered. So `verify-example.m2` alone does not show that I_cP
  fails to be geometrically vertex decomposable; for c = 2, `verify_lex_order_2P.m2` shows that it is.
- The non-induced order was checked for c = 2 only; c = 3 has not been tried.
- Only c = 1 and c = 2 are feasible with this script. For c = 3, cP has 94 lattice points and one lex
  Gröbner basis takes about 3 minutes, so testing all 8! orders is out of reach.

## References

- B. Sturmfels, *Gröbner Bases and Convex Polytopes*, AMS University Lecture Series 8 (1996), Ch. 4 and 8.
- A. Björner, M. Wachs, *Shellable nonpure complexes and posets II*, Trans. AMS 349 (1997).
- P. Klein, J. Rajchgot, *Geometric vertex decomposition and liaison*, Forum Math. Sigma 9 (2021).
- E. Miller, B. Sturmfels, *Combinatorial Commutative Algebra*, GTM 227 (2005), Ch. 1 (Stanley-Reisner
  ideals and Alexander duality).
