Arithmetic and dynamical invariants of the new three-dimensional Keller map

Working preprint, version 0.3, dated 20 July 2026.

This package contains a focused paper about three exact features of the newly
announced three-dimensional Keller map:





the geometry of its Jelonek surface: an explicit line ruling, a finite
universal-homeomorphism normalization, its omitted/singular curve, and the
smoothing and geometric surjectivity that appear in characteristic 3;
over the complex numbers its properness complement has the homology of a
circle and supports the natural three-sheeted cover with S_3 monodromy;



its complete rational fiber distribution over every finite field of odd
characteristic, including the exceptional characteristic 3; and



its exact component-degree recurrences and first dynamical degrees for two
natural source-target identifications.

The point-counting zeta function and Grothendieck class of the Jelonek surface
are recorded as arithmetic and motivic corollaries.

The cubic gateway, exact complex image, and identification of the omitted
curve with the singular locus are treated as background and attributed to the
same-day public analyses. The finite-field enumerator, degree-growth results,
and the normalization/arithmetic synthesis are the contributions of this
note.

Files





paper.tex - LaTeX source.



paper.pdf - compiled working preprint.



verify.py - exact symbolic and finite-field checks.



CITATION.cff - citation metadata for a GitHub release.



Verify the mathematics

The script requires Python 3 and the pinned SymPy version. Either run it in
one command with uv:

uv run --with sympy==1.14.0 python verify.py

or install the requirements first:

python3 -m pip install -r requirements.txt
python3 verify.py

It checks the constant Jacobian, the three-point collision, the binary-cubic
gateway and its inverse charts, the discriminant, cusp, normalization,
singular-curve, and characteristic-3 identities, both exact degree
recurrences, and the stated fiber formulas over several prime fields and over
the quadratic extensions F_9 and F_25. The paper proves the formulas for
all odd prime powers.

Build the PDF

With Tectonic installed:

tectonic paper.tex



Status and responsibility

This is a public working preprint, not a peer-reviewed publication. The author
used OpenAI Codex for substantial assistance with computation, proof
development, literature review, drafting, and verification. AI output is not
treated as mathematical evidence; the exact arguments in the paper and the
reproducible checks are the evidence for the claims.
