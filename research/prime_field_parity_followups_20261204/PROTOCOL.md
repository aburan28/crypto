# Prime-field parity follow-up controls

The integration regression uses the public curves F17, F101 and F211 and
supplies only the ambient order and P,Q to the recovery code. The four
factor-base slots use independent affine hashing at the half-density
threshold. Keep the caller's subgroup order and planted scalar for
verification. Use a fixed 24-round cap and a draw cap of 12(D+1) per round.

Run five configurations on the same 11 target fixtures. Start with a
pair-parity prefix oracle, 4 ceil(log2 N) ambient points, and deferred
modular Bézout elimination. Enable XOR, three ambient points, and online
elimination one at a time, then enable all three. Verify the original
group equation and the caller's scalar residue. Report attempts, parity
queries, accepted rows, failed XOR validations and unit-denominator
rejections. This is a deterministic correctness regression. It does not
time a Rust benchmark or compare with the strongest generic solver.

The separate prior C++ controls retain their frozen protocols and raw
output. The Rust correctness replay is intended to catch interface,
cancellation and recovery mistakes on the same kind of input. No result
here is a scalable performance record.
