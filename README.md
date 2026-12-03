# Near-linear value-query certificates for submodular minimization and tight one-round bounds for hypergraph minimum cut

Chris Blaschke (Ax0s) · Preprint · Version 1.0.0 · [Paper (PDF)](paper/sfm-certificates-one-round.pdf)

## Abstract

We prove two sets of exact results in the value-query and CUT-query models over arbitrary real-valued submodular functions and unweighted hypergraphs. First, for every finite real normalized submodular function `h` on `m >= 1` elements and every point `b` in its base polytope `B(h)`, there exists a family of `O(m log(2m))` value queries forcing `b in B(h')` for every consistent normalized submodular function `h'`. Consequently, `O((m + 1) log(2m + 2))` value queries certify the exact unconstrained minimum of any real-valued submodular function `h`, with a combinatorial verifier (zonotope lower bound plus one `s-t` max flow on a graph with at most `max(1, 2m - 4)` pair edges plus at most `m` terminal edges for the modular term) requiring no real-valued midpoint advice. Combining the isolating-cut framework of Li and Panigrahi and Chekuri and Quanrud with Lee's (`arXiv:2611.03107`) certification and terminal-halving scheme, we obtain `O(n log^3(2n))` value-query certificates for a nontrivial global minimum cut of every real-valued normalized symmetric submodular function on `n >= 2` vertices, including unrestricted-rank weighted hypergraphs, valid against all consistent normalized symmetric submodular functions. Second, on `n`-vertex simple unweighted hypergraphs of fixed rank at most `r >= 2`, one-round randomized global min-cut takes `Theta_r(n^r / log n)` CUT queries for even `r` and `Theta_r(n^(r - 1))` CUT queries for odd `r`, while unrestricted rank takes `Theta(2^n)` one-round queries; one-pass adversarial insertion-stream space is `Theta_r(n^r)` bits for even `r >= 2` and `Theta_r(n^(r - 1) log n)` bits for odd `r >= 3`.

## Main results

- `O(m log(2m))` queries certify submodular base-polytope membership. Exact unconstrained SFM has a near-linear certificate with a zonotope verifier using at most `max(1, 2m - 4)` pair edges plus at most `m` terminal edges.
- `O(n log^3(2n))` queries certify the global nontrivial minimum of a normalized symmetric submodular function, including weighted hypergraph CUT functions of unrestricted rank.
- Fixed-rank one-round min-cut takes `Theta_r(n^r / log n)` CUT queries for even `r` and `Theta_r(n^(r - 1))` for odd `r`; the unrestricted-rank bound is `Theta(2^n)`.
- One-pass insertion-only streaming space is `Theta_r(n^r)` bits for even `r` and `Theta_r(n^(r - 1) log n)` bits for odd `r`.

## Build the paper

With [Tectonic](https://tectonic-typesetting.github.io/) installed, run from the repository root:

```sh
(cd paper && tectonic sfm-certificates-one-round.tex)
```

The bibliography is included as `paper/sfm-certificates-one-round.bbl`; no BibTeX step is needed.

## Verify

Run on Linux with [uv](https://docs.astral.sh/uv/) installed. The runner uses Python 3.12, fixed seeds, and CPU only. On Debian or Ubuntu, install the C compiler, cddlib and GMP headers first: `sudo apt-get install build-essential libcdd-dev libgmp-dev`.

```sh
bash verify/run_all.sh        # quick checks, also used in CI
bash verify/run_all.sh --full # expanded audit replay
```

`verify/61/` checks certificate soundness with GMP-backed rational LPs and rechecks the LP duals with Python fractions. It also checks the one-round gadgets and identities, with one exhaustive test over `2^23` cuts. `--full` runs larger fixed trial counts and more size-seven spot checks. Exact LPs at size seven can take several minutes per case.

## Companion work

The cut certificates paper constructs a sparse representation of all cuts below a threshold given a positive weight floor. This paper certifies an exact optimum without that premise and gives query and space bounds under round and pass restrictions. The spanning trees paper studies graph quantities in different computational models.

- [hypergraph-cut-certificates v1.1.0](https://github.com/chrisblaschke/hypergraph-cut-certificates) · [DOI: 10.5281/zenodo.24732319](https://doi.org/10.5281/zenodo.24732319)
- [expander-spanning-trees v2.0](https://github.com/chrisblaschke/expander-spanning-trees) · [DOI: 10.5281/zenodo.23959688](https://doi.org/10.5281/zenodo.23959688)

Project hub: [nary-causal-hypergraphs](https://github.com/chrisblaschke/nary-causal-hypergraphs).

## License and citation

[MIT](LICENSE) for the verification code; [CC BY 4.0](paper/LICENSE) for the paper. See [CITATION.cff](CITATION.cff) (released December 3, 2026; Zenodo version DOI [10.5281/zenodo.24771024](https://doi.org/10.5281/zenodo.24771024), concept DOI [10.5281/zenodo.24771023](https://doi.org/10.5281/zenodo.24771023)).

## Disclosure

AI systems assisted with proof exploration, adversarial auditing, code verification, and prose editing. Chris Blaschke takes full responsibility for all claims and proofs.
