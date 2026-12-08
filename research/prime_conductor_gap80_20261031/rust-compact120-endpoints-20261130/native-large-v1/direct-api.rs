#[derive(Clone, Debug, PartialEq, Eq)]
struct Compact {
    x: BigUint,
    c: BigUint,
    z: Fp2,
}
type CPoint = Option<Compact>;
impl Context {
    fn validate_compact(&self, p: &Compact) -> Result<()> {
        let f = &self.f;
        require([&p.x, &p.c, &p.z.a, &p.z.b].iter().all(|a| *a < &f.p), "noncanonical compact coordinate")?;
        require(f.mul(&f.d, &f.mul(&p.c, &p.c)) == f.add(&f.add(&f.mul(&f.mul(&p.x, &p.x), &p.x), &f.mul(&self.auxiliary.a, &p.x)), &self.auxiliary.b), "compact cubic")?;
        let n = f.sub(&self.kernel.x, &p.x);
        require(!n.is_zero() && f.norm2(&p.z) == n, "compact norm")?;
        require(f.pow2(&p.z, &self.ell) == miller(f, &self.program, &p.x, &p.c)?, "compact full root")
    }
    // Only previously full-root/norm-validated points enter this group operation.
    fn compact_add(&self, p: &CPoint, q: &CPoint) -> Result<CPoint> {
        let mut counts=self.f.counts.get();
        counts.affine_group_add_calls_including_doubling+=1;
        self.f.counts.set(counts);
        let (p,q) = match (p,q) { (None,_)=>return Ok(q.clone()), (_,None)=>return Ok(p.clone()), (Some(p),Some(q))=>(p,q) };
        let f=&self.f;
        if p.x == q.x && f.add(&p.c,&q.c).is_zero() { return Ok(None); }
        let (num,den) = if p.x == q.x {
            (f.add(&f.mul(&BigUint::from(3u32),&f.mul(&p.x,&p.x)),&self.auxiliary.a), f.mul(&BigUint::from(2u32),&f.mul(&f.d,&p.c)))
        } else {(f.sub(&q.c,&p.c),f.sub(&q.x,&p.x))};
        let lam=f.mul(&num,&f.inv(&den)?);
        let x=f.sub(&f.sub(&f.mul(&f.d,&f.mul(&lam,&lam)),&p.x),&q.x);
        let c=f.sub(&f.mul(&lam,&f.sub(&p.x,&x)),&p.c);
        let h=f.add(&p.c,&f.mul(&lam,&f.sub(&self.kernel.x,&p.x)));
        let den=f.mul(&f.sub(&self.kernel.x,&p.x),&f.sub(&self.kernel.x,&q.x));
        let z=f.scale2(&f.mul2(&f.mul2(&p.z,&q.z),&Fp2{a:self.kernel.y.clone(),b:h}),&f.inv(&den)?);
        Ok(Some(Compact{x,c,z}))
    }
    fn compact_scalar(&self,p:&CPoint,n:u64)->Result<CPoint> {
        let mut n=n;let mut acc=None;let mut base=p.clone();
        while n!=0 {if n&1==1 {acc=self.compact_add(&acc,&base)?;} n>>=1;if n!=0 {base=self.compact_add(&base,&base)?;}}
        Ok(acc)
    }
}
fn cjson(p:&CPoint)->serde_json::Value {
    match p { None=>serde_json::json!(null),Some(p)=>serde_json::json!([p.x.to_string(),p.c.to_string(),p.z.a.to_string(),p.z.b.to_string()]) }
}
fn from_strings(v:&[String;4])->Result<Compact> { Ok(Compact{x:decimal(&v[0])?,c:decimal(&v[1])?,z:Fp2{a:decimal(&v[2])?,b:decimal(&v[3])?}}) }
fn from_value(v:&serde_json::Value)->Result<CPoint> {
    let a=v.as_array().ok_or("oracle point array")?;
    if a.len()==1&&a[0]==0 {return Ok(None);}
    require(a.len()==4,"oracle four coordinates")?;
    let ss:Vec<String>=a.iter().map(|x|x.to_string()).collect();
    Ok(Some(from_strings(&[ss[0].clone(),ss[1].clone(),ss[2].clone(),ss[3].clone()])?))
}
fn sj(p:&Point)->serde_json::Value { match p {None=>serde_json::Value::Null,Some(p)=>serde_json::json!(pair(p))} }
fn emit(file:&mut fs::File,v:serde_json::Value)->Result<()> { writeln!(file,"{}",v)?;file.flush()?;Ok(()) }
fn gpcoords(v:&serde_json::Value)->String {
    if v.is_null() {return "[0]".into();}
    format!("[{}]",v.as_array().unwrap().iter().map(|x|x.as_str().unwrap()).collect::<Vec<_>>().join(","))
}
pub fn direct_main()->Result<()> {
    let args:Vec<String>=env::args().collect();
    if args.get(1).map(String::as_str)==Some("summary") {
        require(args.len()==4,"summary rows.jsonl new-summary.json")?;
        let mut bins:std::collections::BTreeMap<(u64,String),Vec<u128>>=Default::default();
        let text=fs::read_to_string(&args[2])?;let mut count=0usize;
        for line in text.lines() {let v:serde_json::Value=serde_json::from_str(line)?;require(v["verified_against_canonical_lift"]==true,"only verified rows")?;count+=1;
            if v["warmup"]==false {bins.entry((v["scalar"].as_u64().unwrap(),v["model"].as_str().unwrap().to_owned())).or_default().push(v["wall_ns_batch"].as_str().unwrap().parse()?);}}
        require(count==4032&&bins.len()==18,"complete panel reduction")?;
        let mut result=Vec::new();
        for ((scalar,model),mut values) in bins {values.sort_unstable();require(values.len()==192,"32points times6rounds")?;let n=values.len();result.push(serde_json::json!({"scalar":scalar,"model":model,"batches":n,"calls_per_batch":8,"median_batch_ns":((values[n/2-1]+values[n/2])/2).to_string(),"min_batch_ns":values[0].to_string(),"max_batch_ns":values[n-1].to_string()}));}
        fs::write(&args[3],serde_json::to_vec_pretty(&serde_json::json!({"schema":"conductor.scalar-local-diagnostic/v1","rows":count,"summary":result,"scope":"32related points in one toy subgroup,6observed rounds after warmup,shared local host; medians pool points, not independent field instances","speedup_claim":false}))?)?;
        return Ok(());
    }
    require(args.len()==6,"command: qualify|scalar input.json old-native.json GP-large-sums.gpvec new-output-dir")?;
    require(args[1]=="qualify"||args[1]=="scalar","known command")?;
    let input:Input=serde_json::from_slice(&fs::read(&args[2])?)?;
    require(input.ell=="1329227995784915872903164452570400763" && input.subgroup_order=="2489023279","exact120 and toy subgroup binding")?;
    require(input.points.len()==32,"exact32 points")?;
    fs::create_dir(&args[5])?;
    let out=std::path::Path::new(&args[5]);
    let mut rows=fs::OpenOptions::new().create_new(true).write(true).open(out.join("rows.partial.jsonl"))?;
    let old:serde_json::Value=serde_json::from_slice(&fs::read(&args[3])?)?;
    require(old["ell"]==input.ell && old["p"]==input.p,"archived actual instance")?;
    let images=old["images"].as_array().ok_or("images array")?;require(images.len()==32,"old32")?;
    let start=std::time::Instant::now();let ctx=Context::new(&input)?;let setup_ns=start.elapsed().as_nanos();
    let mut points=vec![None];let mut src=vec![None];
    for (i,img) in images.iter().enumerate() {
        require(img["source_point"]==serde_json::json!(input.points[i]),"input coordinates match recorded image")?;
        let coords:[String;4]=serde_json::from_value(img["cover_x_c_a_b"].clone())?;
        let p=from_strings(&coords)?;ctx.validate_compact(&p)?;points.push(Some(p));src.push(Some(read_pair(&input.points[i])?));
    }
    let full_validation_counts=ctx.f.counts.get();
    if args[1]=="qualify" {
        let oracle:serde_json::Value=serde_json::from_slice(&fs::read(&args[4])?)?;
        let oracle=oracle.as_array().ok_or("oracle array")?;require(oracle.len()==1089,"all1089 fixed independent GP rows")?;
        for (index,row) in oracle.iter().enumerate() {
            let i=row[0].as_u64().ok_or("i")? as usize;let j=row[1].as_u64().ok_or("j")? as usize;
            require(i==index/33&&j==index%33,"complete deterministic pair coverage")?;
            let actual=ctx.compact_add(&points[i],&points[j])?;let expected=from_value(&row[2])?;
            emit(&mut rows,serde_json::json!({"kind":"pair","i":i,"j":j,"actual":cjson(&actual),"expected":cjson(&expected)}))?;
            require(actual==expected,"native120 direct addition differs from independently recorded GP canonical image")?;
        }
        let f=&ctx.f;
        // The recorded norm-one unit is (1+s)/(1-s), s^2=2: real=-3, imag=-2.
        let unit=Fp2{a:&f.p-3u32,b:&f.p-2u32};require(f.norm2(&unit).is_one(),"unit norm")?;
        for i in 1..=32 {
            let p=points[i].as_ref().unwrap();let neg=Some(Compact{x:p.x.clone(),c:f.sub(&BigUint::zero(),&p.c),z:Fp2{a:p.z.a.clone(),b:f.sub(&BigUint::zero(),&p.z.b)}});
            let sum=ctx.compact_add(&points[i],&neg)?;
            let bad=Compact{x:p.x.clone(),c:p.c.clone(),z:f.mul2(&p.z,&unit)};
            let norm_preserved=f.norm2(&bad.z)==f.norm2(&p.z);let rejected=ctx.validate_compact(&bad).is_err();
            emit(&mut rows,serde_json::json!({"kind":"inverse_and_bad_fiber","i":i,"sum":cjson(&sum),"norm_preserved":norm_preserved,"full_decoder_rejected":rejected}))?;
            require(sum.is_none()&&norm_preserved&&rejected,"large inverse or corrupt fiber control")?;
        }
        fs::write(out.join("complete.json"),serde_json::to_vec_pretty(&serde_json::json!({"qualification_passed":true,"native_large_pairs":1089,"inverse_pairs":32,"wrong_fiber_rejections":32,"full_input_validations":32,"setup_ns_execution_only":setup_ns,"setup_and_validation_counts":full_validation_counts,"total_counts":ctx.f.counts.get(),"independent_reference":"previously recorded GP canonical images, frozen SHA input","performance_claim":false}))?)?;
        println!("PASS native actual120 direct compact arithmetic:1089 pairs,32 inverses,32 norm-preserving bad fibers");
    } else {
        require(env::var("DIRECT120_QUALIFICATION").is_ok(),"qualification certificate required before scalar panel")?;
        let cert:serde_json::Value=serde_json::from_slice(&fs::read(env::var("DIRECT120_QUALIFICATION")?)?)?;require(cert["qualification_passed"]==true&&cert["native_large_pairs"]==1089,"completed native qualification")?;
        let scalars=[0u64,1,2,17,65537,2147483647,2489023278,2489023279,2489023280];
        // Cache only verification oracles, never timed operation results.
        let mut references=std::collections::BTreeMap::new();
        let mut gp_reference_rows=Vec::new();
        let mut reference_rows=fs::OpenOptions::new().create_new(true).write(true).open(out.join("references.jsonl"))?;
        for i in 1..=32 {for &k in &scalars {
            let source_expected=ctx.source.scalar(&ctx.f,&src[i],&BigUint::from(k))?;
            let expected=match &source_expected {None=>None,Some(s)=>Some(from_strings(&ctx.evaluate_point(s)?.cover_x_c_a_b)?)};
            let pair=(sj(&source_expected),cjson(&expected));
            gp_reference_rows.push(format!("[{i},{k},{},{}]",gpcoords(&pair.0),gpcoords(&pair.1)));
            emit(&mut reference_rows,serde_json::json!({"point":i,"scalar":k,"source":pair.0,"compact":pair.1}))?;
            references.insert((i,k),pair);
        }}
        fs::write(out.join("references.gpvec"),format!("[{}]\n",gp_reference_rows.join(",")))?;
        // One warmup round, six observed rounds; paired order alternates, eight real calls per cell.
        for round in 0..7usize {for i in 1..=32 {for &k in &scalars {
            let mut observed:Vec<(usize,u128,Counts,serde_json::Value)>=Vec::new();
            for slot in 0..2 {let model=(slot+round+i)%2;let before=ctx.f.counts.get();let t=std::time::Instant::now();
                let result=if model==0 {let mut r=None;for _ in 0..8 {r=std::hint::black_box(ctx.source.scalar(&ctx.f,std::hint::black_box(&src[i]),&BigUint::from(k))?);} (t.elapsed().as_nanos(),sj(&r))}
                else {let mut r=None;for _ in 0..8 {r=std::hint::black_box(ctx.compact_scalar(std::hint::black_box(&points[i]),k)?);} (t.elapsed().as_nanos(),cjson(&r))};
                observed.push((model,result.0,ctx.f.counts.get().delta(before),result.1));
            }
            let reference=&references[&(i,k)];
            for (model,ns,counts,result) in observed {let ok=result==if model==0 {reference.0.clone()} else {reference.1.clone()};
                emit(&mut rows,serde_json::json!({"kind":"scalar","round":round,"warmup":round==0,"point":i,"scalar":k,"model":if model==0 {"source_affine"} else {"compact_direct_affine"},"repetitions":8,"wall_ns_batch":ns.to_string(),"counts_batch":counts,"result":result,"verified_against_canonical_lift":ok}))?;
                require(ok,"matched scalar result differs from canonical isogeny image")?;
            }
        }}}
        fs::write(out.join("complete.json"),serde_json::to_vec_pretty(&serde_json::json!({"complete":true,"points":32,"scalars":scalars,"rounds":7,"warmup_rounds":1,"repetitions_per_cell":8,"models":["source_affine","compact_direct_affine"],"rows":4032,"full_input_validations":32,"setup_ns_execution_only":setup_ns,"setup_and_validation_counts":full_validation_counts,"timing_scope":"warm validated operation batches only; setup and canonical-output verification separate; shared local host, no isolation claim","ECDLP_measured":false,"global_End_certified":false}))?)?;
        println!("PASS actual120 matched scalar panel:32points,9scalars,7rounds,8actual calls per cell,4032rows");
    }
    Ok(())
}
#[cfg(test)]
mod direct_tests {
    use super::*;
    #[test]
    fn arbitrary_precision_oracle_preserves_decimal_coordinates() {
        let value:serde_json::Value=serde_json::from_str("[8834235323891921647907945782130947086725891558945145934076389459584510083,0,1,2]").unwrap();
        assert_eq!(from_value(&value).unwrap().unwrap().x.to_string(),"8834235323891921647907945782130947086725891558945145934076389459584510083");
    }
    #[test]
    fn gp_origin_and_decimal_coordinate_encoding() {
        assert_eq!(gpcoords(&serde_json::Value::Null),"[0]");
        assert_eq!(gpcoords(&serde_json::json!(["12","34"])),"[12,34]");
    }
}
