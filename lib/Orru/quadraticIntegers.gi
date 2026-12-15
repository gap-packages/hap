# Theorem 25 in Marcus
InstallGlobalFunction(PrimeFactorisationQuadraticIntegers,
function(R,p)
    local d, factors, f, r;

    d := R!.bianchiInteger;
    factors := [];

    if d mod p = 0 then
         Add(factors,QuadraticIdeal(R, [p,Sqrt(d)]));
         Add(factors,QuadraticIdeal(R, [p,Sqrt(d)]));
         return factors;
    else
        if p = 2 then
            if d mod 4 = 3 then
                Add(factors,QuadraticIdeal(R, [p,1+Sqrt(d)]));
                Add(factors,QuadraticIdeal(R, [p,1+Sqrt(d)]));
                return factors;
            elif d mod 8 = 1 then
                Add(factors,QuadraticIdeal(R, [p,(1+Sqrt(d))/2]));
                Add(factors,QuadraticIdeal(R, [p,(1-Sqrt(d))/2]));
                Add(factors, [0,1]);
                return factors;
            elif d mod 8 = 5 then
                Add(factors, QuadraticIdeal(R, p));
                return factors;
            fi;
        else
            if Jacobi(d, p) = 1 then
                r := RootsMod(d, p);
                Add(factors,QuadraticIdeal(R, [p,r[1]+Sqrt(d)]));
                Add(factors,QuadraticIdeal(R, [p,r[1]-Sqrt(d)]));
                if d mod 4 = 1 then
                    r[2] := (r[1]+1)/2 mod p;
                    r[1] := (1-r[1])/2 mod p;
                    Add(factors, r);
                else
                    Add(factors, [-r[1] mod p,r[1] mod p]);

                fi;
                return factors;
            else 
                Add(factors, QuadraticIdeal(R, p));
                return factors;
            fi;
        fi;
    fi;

end);

InstallGlobalFunction(IdealFactorisationQuadraticIntegers,
function(I)
    local H, N, R, primes, c, d, r, p, e, pp, exponents, factors, pFactors;

    H := I!.hermiteBasis[1]{[1,2]}{[1,2]};
    N := H[1][1]*H[2][2];
    R := AssociatedRing(I);
    d := R!.bianchiInteger;
    factors := [];
    exponents := [];

    # I = O has the empty factorisation (and Factors(1) = [1] would
    # otherwise be treated as a prime).
    if N = 1 then
        return rec(factors := factors, exponents := exponents);
    fi;

    primes := Collected(Factors(N));

    for c in primes do
        pFactors := PrimeFactorisationQuadraticIntegers(R,c[1]);
        if Length(pFactors) = 1 then
            Add(factors, pFactors[1]);
            Add(exponents, c[2]/2);
        else
            if Length(pFactors) = 2 then
                Add(factors, pFactors[1]);
                Add(exponents, c[2]);
            else
                Add(factors, pFactors{[1,2]});
                p := c[1];
                pp := p;
                e := 0;
                while ForAll(Flat(H), x -> x mod pp = 0) do
                    e := e + 1;
                    pp := pp*p;
                od;
                r := pFactors[3];
                if (H/(p^e)*[1,r[1]] mod c[1]) = [0,0] then
                    Add(exponents, c[2]-e);
                    Add(exponents, e);
                else
                    Add(exponents, e);
                    Add(exponents, c[2]-e);
                fi;
            fi;
        fi;
    od;

    return rec(
                factors := Flat(factors),
                exponents :=  exponents
                );
    
end);