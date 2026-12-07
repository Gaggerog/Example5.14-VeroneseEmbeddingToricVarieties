-- Claim: exactly 96 of the 8! orders of the lattice points of P are good (unimodular + lex-VD) for c = 1,
-- and no order of P induces a good placing triangulation T_c of cP for c = 2.
--
-- For every order v_0 > ... > v_7 of the lattice points of P, take the induced order on the
-- lattice points of cP (lex-smallest exponent vector, as in the README), compute in_lex(I_cP)
-- with x_0 = largest point, and test
--   (a) in_lex(I_cP) is squarefree        <=> placing triangulation T_c is unimodular (Sturmfels)
--   (b) its Stanley-Reisner complex (= T_c) is vertex decomposable when the LARGEST vertex
--       (x_0 first) is always shed, cone steps allowed  (= lex-VD).
-- Expected: c=1 -> 96 good orders, c=2 -> 0 good orders
--
-- Usage: load the file in M2, then call
--   runClaim c              -- c = dilation factor (1 or 2); checks all 8! = 40320 orders of P
-- It prints a progress line every 1000 orders; at the end it prints the list of good orders (largest first)
-- and a final summary with the cpu time.
-- Running time: about 40 seconds for c = 1, about 85 minutes for c = 2.
--
-- Verifying the Claim:
--   c = 1: runClaim 1 must end with "tested 40320, in_lex squarefree (T_c unimodular) 396, good (unimodular + lex-VD) 96".
--          At least one squarefree in_lex(I_P) (here 396) certifies a unimodular triangulation of P, hence normality.
--   c = 2: runClaim 2 must end with "tested 40320, in_lex squarefree (T_c unimodular) 88, good (unimodular + lex-VD) 0".

P := {{1,3,1},{0,0,0},{0,0,1},{1,2,1},{1,0,2},{2,1,0},{1,1,0},{1,1,1}};   -- the lattice points of the polytope P
n := #P;

-- lex-VD of a complex given by its facets (lists of variable indices; 0 = largest vertex)
memo := new MutableHashTable;
lexVD := F -> (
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

runClaim = c -> (
    if not instance(c, ZZ) or c < 1 then error "need an integer c >= 1";
    t0 := cpuTime();

    -- all lattice points of cP (P has a unimodular triangulation, so P is normal: sums suffice)
    pts := sort unique apply(compositions(n, c), m -> sum(n, i -> m#i * P#i));
    N := #pts;

    -- toric ideal of cP, computed once in a fixed variable order
    y := getSymbol "y";
    R0 := QQ[y_0..y_(N-1)];
    S := QQ[getSymbol "t", getSymbol "a", getSymbol "b", getSymbol "z"];
    I0 := ker map(S, R0, apply(pts, p -> S_0 * S_1^(p#0) * S_2^(p#1) * S_3^(p#2)));

    -- lex ring: x_0 > x_1 > ... ; x_i will be the i-th largest point
    x := getSymbol "x";
    R := QQ[x_0..x_(N-1), MonomialOrder => Lex];

    -- induced order on cP, largest first, for an order o of P (largest first)
    induced := o -> (
        best := new MutableHashTable;
        for m in compositions(n, c) do (
            u := sum(n, i -> m#i * o#i);
            key := sum(n, i -> m#i * (c+1)^(n-1-i));   -- lex comparison of exponent vectors
            if not best#?u or key < best#u then best#u = key);
        apply(rsort apply(keys best, u -> {best#u, u}), e -> e#1)
    );

    good := 0; tested := 0; nSqfree := 0;
    goodOrders := {};                                     -- collected here, printed at the end
    for p in permutations n do (
        o := apply(p, i -> P#i);
        ord := induced o;                                 -- ord#i = point of variable x_i
        phi := map(R, R0, apply(pts, q -> R_(position(ord, r -> r == q))));
        J := monomialIdeal leadTerm gb phi I0;
        tested = tested + 1;
        if all(flatten entries gens J, mon -> max flatten exponents mon <= 1) then (
            nSqfree = nSqfree + 1;
            -- facets of the Stanley-Reisner complex = complements of the minimal primes
            facetsList := apply(flatten entries gens dual J, mon ->
                select(N, i -> (flatten exponents mon)#i == 0));
            memo = new MutableHashTable;
            if lexVD facetsList then (
                good = good + 1;
                goodOrders = append(goodOrders, o)));
        if tested % 1000 == 0 then
            print("[" | toString(cpuTime() - t0) | " s] tested " | toString tested |
                  ", squarefree " | toString nSqfree | ", good " | toString good);
    );
    if good == 0 then print "No good orders."
    else (
        print("Good orders (largest first):");
        for i from 0 to #goodOrders - 1 do
            print("  " | toString(i + 1) | ": " | toString goodOrders#i));
    print("c=" | toString c | ": tested " | toString tested |
          ", in_lex squarefree (T_c unimodular) " | toString nSqfree |
          ", good (unimodular + lex-VD) " | toString good |
          ", cpu time " | toString(cpuTime() - t0) | " s");
);

-- examples (uncomment to run with  M2 --script verify-example.m2):
-- runClaim 1
-- runClaim 2
