# An explicit counterexample to Wanless's conjecture on Hadamard permanents

Paper: [paper/wanless-counterexample.pdf](paper/wanless-counterexample.pdf)
(source: [paper/wanless-counterexample.tex](paper/wanless-counterexample.tex)).

Wanless conjectured (Linear Multilinear Algebra 53 (2005), 427-433) that the
permanent of every real Hadamard matrix of order `n >= 4` has exact 2-adic
valuation `nu_2(n!) = n - s_2(n)`. This repository exhibits an explicit
normalized Hadamard matrix `H_*` of order 512 with

    per(H_*) = 0  (mod 2^512),

so its permanent has valuation at least 512 > 511 = nu_2(512!), refuting the
conjecture. The proof is computer-assisted:

* a universal congruence `per(H) = 2^511 (1 + X(H) + Y(H)) (mod 2^512)` for
  every normalized Hadamard matrix of order 512, where `X` counts all-one
  3x3 submatrices and `Y` counts crown subgraphs (`K_{4,4}` minus a perfect
  matching) of the normalized binary core, proved by an exact finite
  enumeration (30 block-size patterns reduce to a table of 12 bipartite
  graphs, then to `8(X+Y) mod 16`);
* a verified parity computation on the explicit matrix giving `X(H_*)` even
  and `Y(H_*)` odd, checked on both `H_*` and its transpose by an independent
  bitset algorithm.

The exact permanent of `H_*` has not been computed: the certificate is
consistent both with `per(H_*) = 0` and with a nonzero multiple of `2^512`,
so Wang's original nonvanishing question remains open. The result is
computer-assisted, has not undergone independent peer review or formal
verification, and does not establish the minimal failing order (Lavi's
catalogue reports the valuation equality through order 508).

## Layout

    paper/    the paper (double-column LaTeX source, compiled PDF, figures)
    code/
      hadamard512_binary.txt    the explicit counterexample matrix B_*
                                (512 lines of 512 binary digits, 1 = -1;
                                H_* = J - 2 B_*)
      verify_checkpoint.py      main verifier: certificate tables + matrix
      hadamard512_reduce.py     exact graph reducer
      hadamard512_graph_search.cpp   partition enumerator 1
      hadamard512_independent.cpp    partition enumerator 2
      verify_matrix.cpp         independent bitset matrix verifier
      seeded_switch.cpp         generator of H_* (Sylvester + 50 switches)
      certificate/primary/*.txt      30 raw case tables (enumerator 1)
      certificate/independent/*.txt  30 raw case tables (enumerator 2)
      verification_output.txt   recorded full --regenerate output
    SHA256SUMS

## Verifying

Requires Python >= 3.10 and a C++17 compiler (`g++` by default; set `CXX` to
override).

    sha256sum -c SHA256SUMS
    python3 code/verify_checkpoint.py                  # check stored tables
    python3 code/verify_checkpoint.py --regenerate     # rerun everything

The last line of the output is:

    Verified: per(H*) = 0 modulo 2^512. The exact permanent is not computed.

All arithmetic is exact integer arithmetic: no floating-point estimates, no
sampling of Hadamard matrices for the universal congruence, and no
exponential-time permanent computation are used.

The matrix file has SHA-256 checksum (including the final newline)

    ebacc25881506ae65f437f6af2df0fd026fc70f3002e74235fd230eadbc05d3f

## Published Paper

https://zenodo.org/records/24733916

## References

* E. T. H. Wang, On permanents of (1,-1)-matrices, Israel J. Math. 18
  (1974), 353-361. doi:10.1007/BF02760844
* H. Minc, Permanents, Encyclopedia of Mathematics and its Applications,
  vol. 6, Addison-Wesley, 1978.
* I. M. Wanless, Permanents of matrices of signed ones, Linear Multilinear
  Algebra 53 (2005), 427-433. doi:10.1080/03081080500093990
* U. Chabaud, On the permanent of Sylvester-Hadamard matrices, 2018.
  arXiv:1802.08001
* Y. Lavi, Problem 5: Vanishing Hadamard permanents,
  https://yair-lavi.com/mincs-list/problem-5/

## Note

This result was found with the help of Mistral Large 4 (Mistral AI) inside of VibeCLI.
