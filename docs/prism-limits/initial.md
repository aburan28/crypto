# Retain the rectangle loss

For distinct pairs i,j let the same-bit edges have masses q00,q11
and define r=q00/(q00+q11) if their sum is positive. Let f_j
be the bit-zero share in j. The i-side weighted row cost on these
two edges alone is exactly

    (q00+q11)/(p_i p_j) · (1+(r−f_j)²/(f_j(1−f_j))).

The reverse row uses f_i. Each opposite-bit edge contributes
its normalized flow divided by the destination share. Thus opposite
majorities make simultaneous saturation difficult, whereas aligned
majorities can both saturate only when the minority flow scales
with the minority share. Test the latter on separate light endpoint
equations, keeping the ratios of tiny masses as parameters. The
limiting light rows can still have large normalized costs.
