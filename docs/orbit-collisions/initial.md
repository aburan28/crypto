# Collision geometry for four points

Two unordered pairs in the same inversion orbit cell can be
oriented (x,y),(z,w) with w/z=y/x and inverted complement
ratios. Solving gives s=x+y−1, z=x/s,w=y/s, with
1−z=−(1−y)/s and 1−w=−(1−x)/s. The cross edges (x,z),(y,w)
share a row, while (x,w),(y,z) share a column. To test for
further identifications look for geometric progressions in
the points or their complements. For components of the
compressed matrix try bounding the squared Frobenius norm
by 1/2 using weighted graph inequalities before requiring
singular-value calculations.
