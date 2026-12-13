# A triangular periodic witness in dimension two

At `gamma = 5827/5000`, the certified first-band ratio exceeds
`1.0000063 L_cl`, while `L_one < L_cl`. Throughout the closed interval
`[1.165400, 1.165403]`, we prove `L_one < L_cl < L` (the quantitative
factor `1.0000063` is asserted at the left endpoint `5827/5000`).

Run from this directory with ordinary Python 3.10+:

```sh
python3 -B verify_certificate.py
```

Expect exit status zero and a final `PASS`. No downloads, third-party
libraries, floating-point arithmetic, or numerical eigensolver are needed.
Optimized Python is rejected because the verifier uses assertions.
`proof_verification_output.txt` is a transcript, not an input.

`potential.json` contains both the rational potential and the trial field.
`verify_certificate.py` checks the periodic comparison and invokes
`one_state.py` for the independent radial check. Read `Proof.md` for the
mathematical arguments connecting the integer tests to the theorem.
This is a computer-assisted proof, not a Lean formalization. It neither
determines the sharp constant nor addresses PC-3299's registered
three-dimensional Lean problem.
