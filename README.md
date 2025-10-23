# Shor’s Algorithm (N = 15) in Q#

This project is a compact Q# implementation of Shor’s algorithm to factor **N = 15** using base **a = 2**. It performs Quantum Phase Estimation (QPE) with a custom **QFT**, models modular multiplication by 2 mod 15 as a **rotate-left oracle** on a 4-qubit register, infers the order via **continued fractions**, and computes non-trivial factors with **gcd** checks. Includes clear diagnostics and bounded retries.

---

## How it works

- **Oracle (U):** Multiply-by-2 mod 15 implemented as a rotate-left on a 4-qubit little-endian register (`RotateLeft1_LE`).  
- **QPE:** `PhaseEstimationForU` prepares a counting register in |+>^t, applies controlled \( U^{2^i} \), then runs the inverse QFT and measures an integer \( m \in [0,2^t) \).  
- **Order finding:** `InferOrderFromPhase` converts \( m/2^t \) to a rational via continued fractions to guess the order \( r \) where \( a^r ≡ 1 (mod N) \).  
- **Classical post-processing:** If \( r \) is even and non-trivial, compute \( gcd(a^{r/2} ± 1, N) \) to get the factors.

---

## Files

- `Shor15.qs` — All Q# code (namespace `Shor15`), including QFT, oracle, QPE, math helpers, and `RunShorOn15()` runner.

> Tip: Add `@EntryPoint()` to `RunShorOn15()` if it’s not already present:
```qsharp
@EntryPoint()
operation RunShorOn15() : Unit { ... }
```

---

## Requirements

- **.NET SDK 8+**  
- **Microsoft Quantum Development Kit (QDK)**  
- **VS Code** with the **Q#** extension (optional but recommended)

Install QDK templates (if needed):
```bash
dotnet new -i Microsoft.Quantum.ProjectTemplates
```

---

## Build & Run

Create a Q# console app (or use an existing one):
```bash
dotnet new console -lang "Q#"
```

Copy `Shor15.qs` into the project (replace the default file or add it). Ensure `RunShorOn15` is marked with `@EntryPoint()`.

Run:
```bash
dotnet run
```

---

## What you should see

Runs a bounded number of trials, logging outcomes like:
```
[try] m=12 -> r=4, factors = (3,5)
```
On success you’ll see non-trivial factors `(3,5)`. If a trial yields an odd r or trivial gcds, it retries.

---

## Tuning

- **Counting qubits `t`**: Set in `RunShorOn15()` (default `t = 4`).  
- **Base `a`**: Default `a = 2` (coprime with 15; order 4).  
- **Retries**: The loop in `RunShorOn15()` controls how many attempts are made.

---

## Troubleshooting

- **No factors found this run**: Just run again—QPE is probabilistic.  
- **Entry error**: Ensure `@EntryPoint()` decorates `RunShorOn15()`.  
- **Template issues**: Reinstall QDK templates and confirm .NET SDK 8+.  
- **Namespace collisions**: Keep the namespace `Shor15` consistent with your file/project.

---

## Notes

- This demo targets **N = 15** to keep the oracle simple (rotate-left).  
- For other N, you must implement the appropriate controlled modular-exponentiation oracle \( |x⟩ → |a x mod N⟩ \) and adjust the work-register width.

---

## License

MIT (or your preferred license).
