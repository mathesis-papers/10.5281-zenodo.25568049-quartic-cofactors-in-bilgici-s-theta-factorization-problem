Quartic cofactors in Bilgici's theta factorization problem
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build the self-contained source with Tectonic 0.17.0 using
    tectonic note.tex
or run pdflatex note.tex twice. All references are included in note.tex.

Run the exact polynomial calculations with Python 3.9 or newer using
    python3 check.py
The script uses the standard library. It compares the full polynomials in
equations (1) and (2) over the field of 19 elements and reproduces the orbit tables.
A monomial is a sorted tuple of indices. Polynomial products concatenate
indices and combine equal tuples modulo 19. The test of the theta relations
uses the reduction to residues up to sign in Section 3. The power substitution
sends each variable to X raised to its integer triangular exponent.

The existence theorem is formalized as
D5.S3.Arith.Partitions.BilgiciThetaQuartic.result in
https://github.com/the-omega-institute/trureturing/blob/ab04478fab0c4b57a8c1962571964c375848dfb0/D5/S3/Arith/Partitions/BilgiciThetaQuartic.lean
The coefficient at 1157 distinguishes the cofactor classes of Theorem 2.
The proof in Section 4 uses two initial terms and the explicit identity (2).
The script checks the coefficient test at q^9 and q^28 on all 6859 triples
of coordinates in the eigenbasis U, V, W. Exactly 19 triples pass.
For Section 6 the script compares the first thirteen
coefficients of all components with Euler's product through q^246. They
reproduce the product obstruction of reference [L] using exponents 8 and 11.
The PDF links the companion Lean declarations for the two-test criterion.
