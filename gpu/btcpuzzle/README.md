# gpu/btcpuzzle (moved)

The Pollard-kangaroo interval-ECDLP solver that lived here was moved to a
private Isogeny Labs repository on 2026-11-30, by owner decision F5 option B.
The same move covers `src/cryptanalysis/multi_key_hnp.rs`, the joint HNP
attack on BIP32 HD-wallet keys.

Why: its framing around the Bitcoin puzzle series reads as a key-search tool
to the people this company works with. The technique itself is textbook
(Pollard 1978; van Oorschot–Wiener 1999). The decision, the options that
were weighed, and what the code was are in
[`docs/policy/btcpuzzle-decision.md`](../../docs/policy/btcpuzzle-decision.md)
and in [`SECURITY.md`](../../SECURITY.md), "Decisions under this policy".

The code stays in this repository's git history, which was not rewritten.
Access to the private copy is for authorised engagements under the rules in
`SECURITY.md`.
