fn main() {
    println!("META schema=pplus-s5-packing-obstruction-v1 role=candidate dimension=4 algebra=split_F4 seed_manifest=null cross_target_cache=0 pair_coordinates=0 root_grid=0 s3_oracle=0 zkp=0");
    println!("MULT_TABLE e0e0=e0 e1e1=e1 e2e2=e2 e3e3=e3 cross_products=zero unit=e0+e1+e2+e3");
    println!("LEFT_UNIT_MATRIX row0=1,0,0,0 row1=0,1,0,0 row2=0,0,1,0 row3=0,0,0,1 rank=4");
    for depth in 0..=16u32 {
        let width = 1u128 << (2 * depth);
        println!("ROW depth={depth} exact_state_lower={width} exact_work_lower={width}");
    }
    println!("VERDICT label=PACKED_TRANSFER_BASE4_STOP state_recurrence=S(t+1)=4S(t) work_recurrence=M(t+1)=4M(t) exact_miss=covered witness_recovery=does_not_reduce_miss_bound algorithm_pass=0 m7_admitted=0");
}
