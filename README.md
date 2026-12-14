# Induced lex orders on dilations of an 8-point polytope

Consider the lattice polytope

    P = conv{ (0,0,0), (0,0,1), (1,0,2), (1,1,0), (1,1,1), (1,2,1), (1,3,1), (2,1,0) } ⊂ R^3

P is simplicial with six vertices, its interior lattice points are (1,1,1) and (1,2,1), and its normalized
volume is 15. The eight points above are all the lattice points of P. 

With "order induced from P", we mean the natural lex-order on the points of the dilation 2P naturally induced by the order of the point of P.

The folder contains three scripts:

| file | what it does | running time |
|---|---|---|
| `verify-example.m2` | checks no order of the points P **induces** a unimodular and lex-VD placing triangulation of 2P | 40 s (c = 1), 85 min (c = 2) |
| `verify_lex_order_2P.m2` | checks an order of the 34 points of 2P, **not induced** from P, whose placing triangulation is unimodular and lex-VD | under 1 s |
| `lexsearch_arbitrary_order.py` | the randomized search that found that order | time limit chosen by the user |

Together they show that a lex order on 2P that induces a unimodular and lex-VD triangulation exists, but it cannot be found among the orders induced from P.

## Example 5.14

> Exactly 96 of the 8! = 40320 orders of the lattice points of P are **unimodular and lex-VD** for c = 1, and **no** order
> of P induces a unimodular and lex-VD placing triangulation 2P.

| c | lattice points of cP | orders tested | in_lex squarefree | unimodular and lex-VD |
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
- **Good** means unimodular and lex-VD (used in the scripts). 

## The counter-example (`verify-example.m2`)

```
load "verify-example.m2"
runClaim 1        -- about 40 seconds
runClaim 2        -- about 85 minutes
```

`runClaim c` checks all 8! orders of P. It prints, in this order:

1. a progress line every 1000 orders, with the cpu time so far, for example
   `[9.3 s] tested 9000, squarefree 396, good 96`;
2. at the end, the list of unimodular and lex-VD (`good`) orders, each written from the largest point to the smallest, or
   `No good orders.` if there are none;
3. a final summary with the totals and the cpu time.

### Verifying the Claim

- **c = 1.** `runClaim 1` must end with

      c=1: tested 40320, in_lex squarefree (T_c unimodular) 396, good (unimodular + lex-VD) 96, cpu time ... s

- **c = 2.** `runClaim 2` must end with

      c=2: tested 40320, in_lex squarefree (T_c unimodular) 88, good (unimodular + lex-VD) 0, cpu time ... s

## A non-induced order of 2P works (`verify_lex_order_2P.m2`)

Although no order of P induces a good placing triangulation of 2P, there **is** an order of the 34 lattice
points of 2P whose placing triangulation is unimodular and lex-VD. This order is not induced from any order
of P and it is the following.

From the largest variable x_0 to the smallest x_33 (coordinates of the points of 2P):

```
x_0  (2,6,2)   x_1  (2,5,2)   x_2  (3,4,1)   x_3  (2,4,1)   x_4  (1,3,1)   x_5  (1,3,2)
x_6  (2,3,3)   x_7  (2,4,2)   x_8  (2,3,1)   x_9  (1,2,1)   x_10 (1,2,2)   x_11 (2,3,2)
x_12 (3,3,1)   x_13 (2,2,3)   x_14 (2,2,2)   x_15 (2,2,1)   x_16 (2,2,0)   x_17 (1,1,2)
x_18 (1,1,1)   x_19 (1,1,0)   x_20 (3,2,1)   x_21 (3,2,0)   x_22 (4,2,0)   x_23 (3,1,2)
x_24 (2,0,4)   x_25 (0,0,0)   x_26 (2,1,0)   x_27 (2,1,1)   x_28 (1,0,3)   x_29 (2,1,2)
x_30 (0,0,1)   x_31 (0,0,2)   x_32 (1,0,2)   x_33 (2,1,3)
```

### How the order was found (`lexsearch_arbitrary_order.py`)

The order was found with a **randomized search in Python**. For an arbitrary order of the lattice points of cP, it builds the placing triangulation one point at a time, smallest point
first, so that the last point placed is the largest variable. A branch is dropped as soon as

- a new simplex is not unimodular,
- the link of the new point is not lex-VD, or
- a point that has not been placed yet already lies inside the current convex hull.
