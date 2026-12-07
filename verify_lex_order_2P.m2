-- Check of an order of the 34 lattice points of 2P that is NOT induced from an order of P,
-- but whose placing triangulation of 2P is unimodular and lex-VD.
-- The order was found with a randomized depth-first search (see the README).
--
-- Variables: x_0 > x_1 > ... > x_33 (lex), x_i = i-th largest point of 2P, given by the
-- exponents of a, b, c in f(x_i) = t * a^p1 * b^p2 * c^p3.
--
-- The order, from the largest point x_0 to the smallest x_33:
--   x_0  = (2,6,2)   x_1  = (2,5,2)   x_2  = (3,4,1)   x_3  = (2,4,1)
--   x_4  = (1,3,1)   x_5  = (1,3,2)   x_6  = (2,3,3)   x_7  = (2,4,2)
--   x_8  = (2,3,1)   x_9  = (1,2,1)   x_10 = (1,2,2)   x_11 = (2,3,2)
--   x_12 = (3,3,1)   x_13 = (2,2,3)   x_14 = (2,2,2)   x_15 = (2,2,1)
--   x_16 = (2,2,0)   x_17 = (1,1,2)   x_18 = (1,1,1)   x_19 = (1,1,0)
--   x_20 = (3,2,1)   x_21 = (3,2,0)   x_22 = (4,2,0)   x_23 = (3,1,2)
--   x_24 = (2,0,4)   x_25 = (0,0,0)   x_26 = (2,1,0)   x_27 = (2,1,1)
--   x_28 = (1,0,3)   x_29 = (2,1,2)   x_30 = (0,0,1)   x_31 = (0,0,2)
--   x_32 = (1,0,2)   x_33 = (2,1,3)
--

-- Expected output:
--   true                     (the 34 points are exactly the lattice points of 2P)
--   15                       (degree of K[P] = normalized volume of P)
--   true                     (in_lex(I_2P) is squarefree <=> the placing triangulation is unimodular)
--   (120, 30)                (degree, codimension of in_lex(I_2P); sanity checks, see below)
--   true                     (the Stanley-Reisner complex of in_lex(I_2P) is lex-VD)
--
-- Why degree 120 and codimension 30. in_lex(I_2P) and I_2P have the same Hilbert function, and the
-- squarefree in_lex(I_2P) is the Stanley-Reisner ideal of the placing triangulation T of 2P.
--   degree 120: Note that vol(P) = degree K[P] = 15, so vol(2P) = 2^3 * 15 = 120.
--               deg K[2P] = normalized volume of 2P = 120, and the degree of a
--               Stanley-Reisner ring is its number of facets. So T has 120 tetrahedra covering a volume
--               of 120, each of normalized volume 1: T is unimodular. A wrong or missing point would
--               change the degree.
--   codim 30:   dim K[2P] = 3 + 1 = 4 (cone over a 3-dimensional polytope), and there are 34 variables,
--               so codim = 34 - 4 = 30. So the facets of T are tetrahedra: T triangulates a 3-dimensional
--               polytope.

R=QQ[x_0,x_1,x_2,x_3,x_4,x_5,x_6,x_7,x_8,x_9,x_10,x_11,x_12,x_13,x_14,x_15,x_16,x_17,x_18,x_19,x_20,x_21,x_22,x_23,x_24,x_25,x_26,x_27,x_28,x_29,x_30,x_31,x_32,x_33,MonomialOrder=>Lex];
S=QQ[t,a,b,c];
f=map(S,R,{t*a^2*b^6*c^2,t*a^2*b^5*c^2,t*a^3*b^4*c^1,t*a^2*b^4*c^1,t*a^1*b^3*c^1,t*a^1*b^3*c^2,t*a^2*b^3*c^3,t*a^2*b^4*c^2,t*a^2*b^3*c^1,t*a^1*b^2*c^1,t*a^1*b^2*c^2,t*a^2*b^3*c^2,t*a^3*b^3*c^1,t*a^2*b^2*c^3,t*a^2*b^2*c^2,t*a^2*b^2*c^1,t*a^2*b^2*c^0,t*a^1*b^1*c^2,t*a^1*b^1*c^1,t*a^1*b^1*c^0,t*a^3*b^2*c^1,t*a^3*b^2*c^0,t*a^4*b^2*c^0,t*a^3*b^1*c^2,t*a^2*b^0*c^4,t*a^0*b^0*c^0,t*a^2*b^1*c^0,t*a^2*b^1*c^1,t*a^1*b^0*c^3,t*a^2*b^1*c^2,t*a^0*b^0*c^1,t*a^0*b^0*c^2,t*a^1*b^0*c^2,t*a^2*b^1*c^3});

-- (0) the 34 points are exactly the lattice points of 2P (sums of two lattice points of P, P is normal)
-- and the normalized volume of P is 15 (degree of K[P], i.e. of the toric ideal I_P)
P = {{1,3,1},{0,0,0},{0,0,1},{1,2,1},{1,0,2},{2,1,0},{1,1,0},{1,1,1}};   -- the lattice points of the polytope P
pts = apply(gens R, v -> drop(first exponents f v, 1));
print(sort pts == sort unique apply(compositions(#P, 2), m -> sum(#P, i -> m#i * P#i)));

N := #P;
R0 := QQ[y_0..y_(N-1)];
IP := ker map(S, R0, apply(P, p -> t * a^(p#0) * b^(p#1) * c^(p#2)));
print degree IP    -- degree K[P] = normalized volume of P = 15

-- (1) in_lex(I_2P) is squarefree
I=ker f;     
J=ideal leadTerm I;
print(J==radical J);
print(degree J, codim J);

-- (2) its Stanley-Reisner complex (= the placing triangulation of 2P) is lex-VD:
-- always shed the largest remaining vertex (smallest index), cone steps allowed
memo = new MutableHashTable;
lexVD = F -> (
    if #F <= 1 then return true;
    F = sort F;
    if memo#?F then return memo#F;
    v := min flatten F;                                  -- largest vertex
    lk := apply(select(F, f -> member(v, f)), f -> delete(v, f));
    -- facets not containing v; = facets of the deletion once the shedding check holds
    -- shedding check: every facet of lk is contained in some facet of dl (no face of lk is a facet of the deletion)
    dl := select(F, f -> not member(v, f));
    res := if #dl == 0 then lexVD lk
        else all(lk, g -> any(dl, h -> isSubset(g, h))) and lexVD lk and lexVD dl;
    memo#F = res;
    res
);
-- facets of the Stanley-Reisner complex = complements of the minimal primes
facetsList = apply(flatten entries gens dual monomialIdeal J, mon ->
    select(numgens R, i -> (flatten exponents mon)#i == 0));
print lexVD facetsList;
