// Coordinate-only boundary for the unchanged, independently checked Miller core.
use serde_json::Value;

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum CompactPoint {
    Origin,
    Finite { coordinates: [String; 4] },
}
// An explicit map boundary is required: serde's internally tagged unit variant
// accepts extra fields even with enum deny_unknown_fields (retained qualify-a).
impl<'de> Deserialize<'de> for CompactPoint {
    fn deserialize<D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Self, D::Error> {
        use serde::de::Error;
        let value = Value::deserialize(deserializer)?;
        let map = value
            .as_object()
            .ok_or_else(|| D::Error::custom("compact point must be an object"))?;
        match map.get("kind").and_then(Value::as_str) {
            Some("origin") if map.len() == 1 => Ok(Self::Origin),
            Some("finite") if map.len() == 2 && map.contains_key("coordinates") => {
                let coordinates =
                    serde_json::from_value(map["coordinates"].clone()).map_err(D::Error::custom)?;
                Ok(Self::Finite { coordinates })
            }
            _ => Err(D::Error::custom(
                "invalid compact point kind, fields or origin payload",
            )),
        }
    }
}
#[derive(Clone, Copy)]
pub struct CompactMark(Counts);

pub struct CompactContext {
    ctx: Context,
    d2: BigUint,
    inv_d2: BigUint,
    pub source_object_uid: String,
    pub cover_object_uid: String,
}
fn canonical_decimal(s: &str) -> Result<BigUint> {
    let value = decimal(s)?;
    require(value.to_string() == s, "noncanonical decimal coordinate")?;
    Ok(value)
}
impl CompactContext {
    pub fn new(parameters: &Value) -> Result<Self> {
        let input: Input = serde_json::from_value(parameters.clone())?;
        require(
            input.points.is_empty(),
            "class parameters must not contain source query points",
        )?;
        let ctx = Context::new(&input)?;
        let d2 = ctx.f.mul(&ctx.f.d, &ctx.f.d);
        let inv_d2 = ctx.f.mul(&ctx.inv_d, &ctx.inv_d);
        Ok(Self {
            ctx,
            d2,
            inv_d2,
            source_object_uid: input.source_object_uid,
            cover_object_uid: input.cover_object_uid,
        })
    }
    pub fn mark(&self) -> CompactMark {
        CompactMark(self.ctx.f.counts.get())
    }
    pub fn counts_since(&self, mark: CompactMark) -> Value {
        serde_json::to_value(self.ctx.f.counts.get().delta(mark.0)).unwrap()
    }
    pub fn cumulative_counts(&self) -> Value {
        serde_json::to_value(self.ctx.f.counts.get()).unwrap()
    }
    pub fn validate_and_project(&self, point: &CompactPoint) -> Result<Option<[String; 2]>> {
        let CompactPoint::Finite { coordinates } = point else {
            return Ok(None);
        };
        let x = canonical_decimal(&coordinates[0])?;
        let c = canonical_decimal(&coordinates[1])?;
        let a = canonical_decimal(&coordinates[2])?;
        let b = canonical_decimal(&coordinates[3])?;
        let f = &self.ctx.f;
        require(
            [&x, &c, &a, &b].iter().all(|v| *v < &f.p),
            "coordinate outside prime field",
        )?;
        let rhs = f.add(
            &f.add(
                &f.mul(&f.mul(&x, &x), &x),
                &f.mul(&self.ctx.auxiliary.a, &x),
            ),
            &self.ctx.auxiliary.b,
        );
        require(
            f.mul(&f.d, &f.mul(&c, &c)) == rhs,
            "compact auxiliary equation",
        )?;
        let n = f.sub(&BigUint::zero(), &f.sub(&x, &self.ctx.kernel.x));
        require(!n.is_zero(), "exceptional finite root chart")?;
        let z = Fp2 { a, b };
        let value = miller(f, &self.ctx.program, &x, &c)?;
        require(f.pow2(&z, &self.ctx.ell) == value, "compact root power")?;
        require(f.norm2(&z) == n, "compact prescribed norm")?;
        let projected = Affine {
            x: f.mul(&f.d, &x),
            y: f.mul(&self.d2, &c),
        };
        require(
            self.ctx.source.member(f, &projected),
            "projection off source model",
        )?;
        // q divides the declared ambient order (checked by Context::new), so
        // [q]R=O also establishes [N]R=O without a second scalar multiplication.
        require(
            self.ctx
                .source
                .scalar(f, &Some(projected.clone()), &self.ctx.q)?
                .is_none(),
            "projection outside declared subgroup/order",
        )?;
        Ok(Some(pair(&projected)))
    }
    pub fn lift_projection(&self, point: Option<&[String; 2]>) -> Result<CompactPoint> {
        let Some(coordinates) = point else {
            return Ok(CompactPoint::Origin);
        };
        let projected = Affine {
            x: canonical_decimal(&coordinates[0])?,
            y: canonical_decimal(&coordinates[1])?,
        };
        let f = &self.ctx.f;
        require(
            self.ctx.source.member(f, &projected),
            "lift input off projection curve",
        )?;
        require(
            self.ctx
                .source
                .scalar(f, &Some(projected.clone()), &self.ctx.q)?
                .is_none(),
            "lift input outside declared subgroup",
        )?;
        let x = f.mul(&projected.x, &self.ctx.inv_d);
        let c = f.mul(&projected.y, &self.inv_d2);
        let value = miller(f, &self.ctx.program, &x, &c)?;
        let n = f.sub(&self.ctx.kernel.x, &x);
        require(!n.is_zero(), "zero prescribed lift norm")?;
        require(
            f.norm2(&value) == f.pow(&n, &self.ctx.ell),
            "lift function norm identity",
        )?;
        let scalar = f.inv(&f.pow(&n, &self.ctx.k))?;
        let z = f.scale2(&f.pow2(&value, &self.ctx.e), &scalar);
        require(
            f.pow2(&z, &self.ctx.ell) == value && f.norm2(&z) == n,
            "lift root and norm verification",
        )?;
        require(
            f.mul(&f.d, &x) == projected.x && f.mul(&self.d2, &c) == projected.y,
            "lift projection mismatch",
        )?;
        Ok(CompactPoint::Finite {
            coordinates: [
                x.to_string(),
                c.to_string(),
                z.a.to_string(),
                z.b.to_string(),
            ],
        })
    }
    // Query-equivalent baseline retained only for the declared comparison control.
    pub fn lift_via_forward_reference(&self, point: Option<&[String; 2]>) -> Result<CompactPoint> {
        let Some(coordinates) = point else {
            return Ok(CompactPoint::Origin);
        };
        let projected = Affine {
            x: canonical_decimal(&coordinates[0])?,
            y: canonical_decimal(&coordinates[1])?,
        };
        let f = &self.ctx.f;
        require(
            self.ctx.source.member(f, &projected),
            "reference lift source membership",
        )?;
        let inverse = inverse_mod(&self.ctx.ell, &self.ctx.q)?;
        let source = self
            .ctx
            .source
            .scalar(f, &Some(projected.clone()), &inverse)?
            .ok_or("reference inverse image is origin")?;
        let image = self.ctx.evaluate_point(&source)?;
        require(
            image.dual_projection == pair(&projected),
            "reference projection mismatch",
        )?;
        Ok(CompactPoint::Finite {
            coordinates: image.cover_x_c_a_b,
        })
    }
}
