namespace Shor15 {
    open Microsoft.Quantum.Intrinsic;
    open Microsoft.Quantum.Canon;
    open Microsoft.Quantum.Math;
    open Microsoft.Quantum.Convert;
    open Microsoft.Quantum.Diagnostics;

    // ------------------------------
    // Utilities: bits/ints & math
    // ------------------------------
    function ResultsToIntLE(bits : Result[]) : Int {
        mutable v = 0;
        for i in 0 .. Length(bits) - 1 {
            if bits[i] == One {
                set v += 1 <<< i;
            }
        }
        return v;
    }

    function GCD(aIn : Int, bIn : Int) : Int {
        mutable a = AbsI(aIn);
        mutable b = AbsI(bIn);
        while b != 0 {
            let t = a % b;
            set a = b;
            set b = t;
        }
        return a;
    }

    function PowMod(base : Int, exp : Int, modN : Int) : Int {
        mutable res = 1 % modN;
        mutable b = ((base % modN) + modN) % modN;
        mutable e = exp;
        while e > 0 {
            if (e &&& 1) == 1 {
                set res = (res * b) % modN;
            }
            set b = (b * b) % modN;
            set e = e >>> 1;
        }
        return res;
    }

    // Continued-fraction based rational approximation of m / 2^t
    function ContinuedFractionDenom(m : Int, t : Int, maxDen : Int) : Int {
        // Target real x = m / 2^t
        mutable num = m;
        mutable den = 1 <<< t;

        let g = GCD(num, den);
        set num = num / g;
        set den = den / g;

        // Continued fraction expansion for num/den
        mutable aList : Int[] = [];
        mutable n = num;
        mutable d = den;

        // build partial quotients
        while d != 0 and Length(aList) < 32 {
            let a0 = n / d;
            set aList += [a0];
            let r = n - a0 * d;
            set n = d;
            set d = r;
        }

        // best convergent with denominator <= maxDen
        mutable pPrev = 1;
        mutable qPrev = 0;
        mutable p = aList[0];
        mutable q = 1;

        if q <= maxDen and Length(aList) == 1 {
            return q;
        }

        for i in 1 .. Length(aList) - 1 {
            let ai = aList[i];
            let pNext = ai * p + pPrev;
            let qNext = ai * q + qPrev;
            if qNext > maxDen {
                return q; // previous is best within bound
            }
            set pPrev = p;
            set qPrev = q;
            set p = pNext;
            set q = qNext;
        }
        return q;
    }

    // Given measurement m/2^t ≈ s/r, extract a plausible order r.
    function InferOrderFromPhase(m : Int, t : Int, a : Int, N : Int) : Int {
        if m == 0 { return 0; }
        let rCand = ContinuedFractionDenom(m, t, N);
        if rCand > 0 and PowMod(a, rCand, N) == 1 {
            return rCand;
        }
        // try a few small multiples in case the phase reduced
        for k in 2 .. 6 {
            let rk = rCand * k;
            if rk > 0 and rk <= 2 * N and PowMod(a, rk, N) == 1 {
                return rk;
            }
        }
        return 0;
    }

    // ------------------------------
    // QFT on |q[0] ... q[t-1]> (little-endian). Inverse is the Adjoint.
    // Uses R1(theta) (phase on |1>) and its controlled form.
    // ------------------------------
    operation QFT(qs : Qubit[]) : Unit is Adj + Ctl {
        let n = Length(qs);

        for i in 0 .. n - 1 {
            // Controlled phase rotations from higher-index qubits onto i
            for j in i + 1 .. n - 1 {
                let k = j - i + 1;
                let angle = 2.0 * PI() / IntAsDouble(1 <<< k);
                // apply controlled R1(angle) on target qs[i] controlled by qs[j]
                Controlled R1([qs[j]], (angle, qs[i]));
            }
            H(qs[i]);
        }

        // Bit-reversal via swaps
        for i in 0 .. (n / 2) - 1 {
            SWAP(qs[i], qs[n - 1 - i]);
        }
    }

    // ------------------------------
    // Oracle for N=15, a=2: |x> -> |2x mod 15>.
    // For a 4-bit register, this is rotate-left by 1 on 0..14 (and |15> fixed).
    // Thus U^(2^k) = rotate-left by (2^k mod 4).
    // ------------------------------
    operation RotateLeft1_LE(reg : Qubit[]) : Unit is Adj + Ctl {
        let n = Length(reg);
        if n != 4 {
            fail "This demo expects a 4-qubit register (N=15).";
        }
        // [q0,q1,q2,q3] -> [q3,q0,q1,q2]
        SWAP(reg[3], reg[2]);
        SWAP(reg[2], reg[1]);
        SWAP(reg[1], reg[0]);
    }

    operation ControlledRotateLeftBy(controls : Qubit[], reg : Qubit[], k : Int) : Unit {
        let r = ((k % 4) + 4) % 4;
        if r == 0 { return (); }
        for _ in 1 .. r {
            Controlled RotateLeft1_LE(controls, reg);
        }
    }

    // Apply controlled-U^(2^j) where U is multiply-by-2 mod 15 (rotate-left-by-1).
    operation ApplyControlledUPower2j(ctrl : Qubit, reg : Qubit[], j : Int) : Unit {
        let pow2 = 1 <<< j;
        ControlledRotateLeftBy([ctrl], reg, pow2);
    }

    // ------------------------------
    // QPE for U with t counting qubits (little-endian).
    // Returns the measured integer m in [0, 2^t).
    // ------------------------------
    operation PhaseEstimationForU(t : Int, a : Int, N : Int, work : Qubit[]) : Int {
    use count = Qubit[t];

    // 1) put counting register into |+>^t
    for i in 0 .. t - 1 { H(count[i]); }

    // 2) apply controlled-U^(2^i) from count[i] onto work
    for i in 0 .. t - 1 {
        ApplyControlledUPower2j(count[i], work, i);
    }

    // 3) inverse QFT on counting register, then measure
    Adjoint QFT(count);

    // Build integer m directly from measurements (little-endian)
    mutable m = 0;
    for i in 0 .. t - 1 {
        let r = M(count[i]);
        if r == One {
            set m += 1 <<< i;
        }
    }

    ResetAll(count);
    return m;
}


    // Prepare |1> in the 4-qubit work register (little-endian).
    operation PrepareOneLE(reg : Qubit[]) : Unit {
        X(reg[0]); // |0001>
    }

    // One Shor trial for N=15 and chosen a (here a=2).
    // Returns (success, p, q).
    operation ShorTrial(N : Int, a : Int, t : Int) : (Bool, Int, Int) {
        use work = Qubit[4];
        PrepareOneLE(work);

        let m = PhaseEstimationForU(t, a, N, work);
        ResetAll(work);

        let r = InferOrderFromPhase(m, t, a, N);
        if r == 0 or (r % 2) == 1 {
            Message($"[try] m={m} -> r={r} (reject: r missing or odd)");
            return (false, 1, 1);
        }

        let aHalf = PowMod(a, r / 2, N);
        if aHalf == 1 or aHalf == N - 1 {
            Message($"[try] m={m} -> r={r}, a^(r/2) mod N = {aHalf} (trivial)");
            return (false, 1, 1);
        }

        let p = GCD(aHalf - 1, N);
        let q = GCD(aHalf + 1, N);
        if p == 1 or p == N or q == 1 or q == N {
            Message($"[try] m={m} -> r={r}, gcds = ({p},{q}) (trivial)");
            return (false, 1, 1);
        }

        Message($"[success] m={m}, r={r}, factors = ({p},{q})");
        return (true, p, q);
    }


    operation RunShorOn15() : Unit {
        let N = 15;
        let a = 2; // gcd(a,N)=1, order r=4 for N=15
        let t = 4; // counting register size

        mutable done = false;
        mutable p = 1;
        mutable q = 1;

        for attempt in 1 .. 12 { // bounded retries for demo
            let (ok, fp, fq) = ShorTrial(N, a, t);
            if ok {
                set p = fp;
                set q = fq;
                set done = true;
                return();
            }
        }

        if done {
            Message($"Shor demo complete: {N} = {p} × {q}");
        } else {
            Message("Shor demo: no non-trivial factors found this run (try again).");
        }
    }
}
