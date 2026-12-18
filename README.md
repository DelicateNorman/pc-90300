# PC-90300 | Persistent memory for Majorana correlations

[Paper (PDF)](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [Technical record](trace/actions.jsonl)

**Partial result.** For k persistent qubits, when each refined branch sees the incoming copy inside a stabilizer or Gaussian code of at most 2k logical qubits, the fixed-error copy cost is

$$\Theta\left(\frac{n^4\log n}{n^2+k^4}\right).$$

[Titov #3180](https://github.com/OpenRSI-Foundation/physics-commons/issues/3180) gives the Pauli-stabilizer case. The extension here covers arbitrary orthogonal rotations of mode parities. Equation (5a) gives the exact full quartic compression energy; §6 gives a Gaussian width-zero measurement with all signals visible and Pauli width at least 2n−1, as well as a circuit application with continuous rotations.

The proof allows unrelated codes per branch and arbitrary memory lifetime. It includes adaptive Clifford instruments. At memory dimension n³ the Ω(n² log n) lower bound even tolerates O(√n) extra arbitrary gate legs per round. It uses a deletion graph, conditional likelihoods and two almost disjoint information sets. The upper bound combines small blocks with two Bell stages and works without the restriction. Section 8 exhibits an instrument showing why the lower-bound argument does not extend by dimension alone. **The unrestricted yes/no question remains open here.**

## Reproduction

Python 3.12.3, NumPy 2.5.5; the proof does not depend on numerical checks. Run in this directory, without Python optimization:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/check.py
```

Compare [diagnostics.txt](diagnostics.txt) (allow floating-point differences). The tests include a negative projection control, binary enumeration, direct adaptive Kraus evolution and a complete Pauli-twirled example.

For [Qian's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2887), download the pinned calibration into a separate working location or use the following commands here:

```sh
curl -fsSL https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/majorana-correlations-persistent-memory/verify.py -o verify.py
OPENBLAS_NUM_THREADS=1 python3 -I -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -I -B verify.py --check-json submission/candidate.json
```

[Calibration output](check_output.txt) · [Small family](submission/candidate.json) · [Assessment](candidate_output.txt). These check conventions and states, not an asymptotic proof. For the PDF, use Pandoc and TeX Live with the packages in style.tex:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver credit, 50% each: supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, proof, code and writing. Text and data CC BY 4.0; code Apache-2.0.
