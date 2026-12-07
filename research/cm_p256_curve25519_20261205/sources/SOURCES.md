# Sources checked

Fetched 2026-12-05T23:5xZ UTC by a web-fetch subagent (Haiku) of this session; values copied as printed, nothing converted. Each value below was recomputed independently with PARI/GP 2.15.4 in `../gp/`; the comparison is in `../REPORT.md` section 10.

## Knowledge base (research-kb) and curve database (ecdb)

- `research-kb` MCP server: not loaded in this runtime (ToolSearch found no `search_knowledge`/`kb_status` tool); the repository wrapper `scripts/research-kb status` answered `research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH` (no sibling crypto-autoresearcher checkout in the container).
- Lead atlas: `tools/lead_atlas.py` is not in this checkout (it lives in the sibling crypto-autoresearcher checkout, which is absent).
- `ecdb` MCP server: configured in `.mcp.json` (HTTP, `ECDB_TOKEN` from secret `ecdb/api`); no token in the environment and no `aws` CLI to fetch the secret, so the server was not reachable. Fallback: the in-repository curve registry `docs/curves/registry.json` (both curves present with `trace`, `order`, `j`, and `end: unk`) and `docs/curves/standards/parameters.json`.
- Fallback sweep (lesson L-f2ff07653111): `grep -rli "CM discriminant|CM field|class number|complex multiplication" research/*/README.md` → 20 study directories, none about P-256 or Curve25519 CM structure (they concern P-224 class-number work, conductor-gap pairs, CryptoPro-B CM map checks, full-volcano classes); `grep -rli "curve25519|secp256r1|P-256"` → Curve25519 studies are all index-calculus / algebraic-decomposition work, not CM structure. No prior in-repository record of the CM field, conductor or volcano level of either curve was found (not proof of absence).

## DiSSECT (https://dissect.crocs.fi.muni.cz), HTTP 200

### secp256r1 (https://dissect.crocs.fi.muni.cz/curve/secp256r1)

- Trace t: `0x4319055358e8617b0c46353d039cdaaf`
- Embedding degree k: `0x555555550000000055555555555555553ef7a8e48d07df81a693439654210c70`
- CM discriminant: `-0x3ee69e4c05512a2feb42c40318a014ae4c618ec481b963d8454f2455ea5e97c5b`
- discriminant() trait (cm_disc, factorization, max_conductor): "NO DATA (timed out)"
- class_number() (upper, lower): "NO DATA (timed out)"
- embedding(): embedding_degree_complement `0x3`, complement_bit_length `0x2`
- twist_order(deg=1): twist_cardinality `0xffffffff0000000100000000000000004319055458e8617b0c46353d039cdaaf`; factorization None
- kn_factorization(k=1): (+) `['0x2','0x5','0x757','0xa82b2cb','0x54f36f23a5ecfa8925ac64ae11bc09513b09aa3f8eb3ce85b0e639']`, largest_factor_bitlen `0xd7`; (−) `['0x2','0x2','0x2','0x2','0x3','0x47','0x83','0x175','0xd4f','0x4429','0x952d','0xb25b1dd','0x251a76f7','0xe95f681f97','0x87b23e9d09d3e637b2aa341']`, largest_factor_bitlen `0x5c`
- trace_factorization(deg=1): factors `['0x71','0x9d9','0x31a9','0x34a4df','0x182f43483a7c4142681']`
- volcano(l=2): crater_degree `0x0`, depth `0x0`; torsion_extension(l=2..17), isogeny_extension(l=2..19), volcano(l=2..19) present on the page (not copied)

### Curve25519 (https://dissect.crocs.fi.muni.cz/curve/Curve25519)

- Trace t: `-0xa6f7cef517bce6b2c09318d2e7ae9f7a`
- Embedding degree k: `0x2aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaae2529a51b2944ce6403108464d3a352`
- CM discriminant: `-0x64c66bee483cf65c231138c2de80a413a110920000d1b1d90bf4b83b29b3ce64`
- discriminant(): cm_disc None; factorization None; max_conductor None
- class_number(): "NO DATA (timed out)"
- embedding(): embedding_degree_complement `0x6`, complement_bit_length `0x3`
- twist_order(deg=1): twist_cardinality `0x7fffffffffffffffffffffffffffffff5908310ae843194d3f6ce72d18516074`; factorization None
- kn_factorization(k=1): (+) `['0x3','0x7','0x7','0x1d','0x1f','0x89','0x32fed5','0xc58ab26a0e6f385bb2c51','0x303a71a5c04234d25e0b332f35192735']`, bitlen `0x7e`; (−) `['0x13','0x267989','0x3d1e595b7','0xbbc0d57b651af9770bf4c5c686d490234e42764d3093394f3']`, bitlen `0xc4`
- trace_factorization(deg=1): factors `['0x2','0x3','0xd','0x14193938499049','0x1b43fb5e36b92235a3']`

## std-curves (https://std.neuromancer.sk, redirected from neuromancer.sk/std), HTTP 200

### nist/P-256

- p `0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff`, a `0xffffffff00000001000000000000000000000000fffffffffffffffffffffffc`, b `0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b`
- G `(0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296, 0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5)`, n `0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551`, h `0x1`, seed `C49D360886E704936A6678E1139D26B7819F7E90`
- j-invariant 7958909377132088453074743217357398615041065282494610304372115906626967530147
- Trace of Frobenius 89188191154553853111372247798585809583
- Discriminant (curve model) 47064476442213300654454205837611899485069387829947879813735601543372794627813
- Anomalous false; Supersingular false; Conductor 1 (the page's "Conductor" is the cofactor/field-extension conductor, not the CM conductor)
- Embedding degree 38597363070118749587565815649802524509998985074711920114140753020356170681456
- CM-discriminant −455213823400003756884736869668539463648899917731097708475249543966132856781915

### other/Curve25519

- p `0x7fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffed`, A `0x76d06`, B `0x01`, G `(0x09, 0x20ae19a1b8a086b4e01edd2c7748d14c923d4d7e6d7c61b229e9c5a27eced3d9)`, n `0x1000000000000000000000000000000014def9dea2f79cd65812631a5cf5d3ed`, h `0x08`
- j-invariant 39240375672115510010799456308813573486606784421612167109713554819120306934551
- Trace of Frobenius −221938542218978828286815502327069187962
- Discriminant (curve model) 3789438435840; no CM discriminant, embedding degree or twist order given

## SafeCurves (https://safecurves.cr.yp.to/{disc,twist,transfer}.html)

- HTTP 502 on two attempts each (2026-12-05 ~23:5x UTC); not retrieved. The SafeCurves criterion "|D| > 2^100" is cited from memory of the site's rule and is marked as such in the report.

## Primary references (mathematics)

1. A. Sutherland, MIT 18.783 (2023), Lecture 13 (Frobenius, order inclusions) and Lecture 16 (trace, norm, degree). https://math.mit.edu/classes/18.783/2023/LectureNotes13.pdf, .../LectureNotes16.pdf
2. D. Kohel, Endomorphism rings of elliptic curves over finite fields, PhD thesis, Berkeley 1996 (volcano structure: floor ⇔ one rational ℓ-isogeny when ℓ | f_π).
3. M. Fouquet, F. Morain, Isogeny volcanoes and the SEA algorithm, ANTS-V (2002).
4. A. Sutherland, Isogeny volcanoes, ANTS-X (2012). https://arxiv.org/abs/1208.5370
5. H. Cohen, A Course in Computational Algebraic Number Theory, §5.10 (class number, Dirichlet class number formula h(D) = w√|D| L(1,χ_D)/(2π)).
6. R. Gallant, R. Lambert, S. Vanstone, Faster point multiplication on elliptic curves with efficient endomorphisms, CRYPTO 2001 (GLV).
7. D. J. Bernstein, Curve25519: new Diffie-Hellman speed records, PKC 2006; RFC 7748.
8. NIST FIPS 186-4 / SP 800-186 (P-256 parameters); SEC 2 v2 (secp256r1, secp256k1).
