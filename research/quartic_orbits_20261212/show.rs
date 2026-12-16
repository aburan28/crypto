//! Print one signed CSV row as equations. Example: ./show 5 19 -
fn format_terms(code:&str,plane:bool)->String {
    if code=="-" {return "absent".into();}
    let mut terms=Vec::new();
    for (k,u) in code.chars().enumerate() {
        if u=='0' {continue;}
        let mut term=Vec::new();
        let (x,y,z)=if plane {
            let d=(0..=4).find(|d| k<(d+1)*(d+2)/2).unwrap();
            let i=k-d*(d+1)/2;
            (i,d-i,4-d)
        } else {(k,0,0)};
        if u!='1' || x+y+z==0 {term.push(u.to_digit(17).unwrap().to_string());}
        for (n,s) in [(x,"x"),(y,"y"),(z,"z")] {
            if n==1 {term.push(s.to_string());}
            if n>1 {term.push(format!("{s}^{n}"));}
        }
        terms.push(term.join("*"));
    }
    let f=terms.join(" + ");
    if plane {format!("{f} = 0")} else {format!("y^2 = {f}")}
}
fn main() {
    let key:Vec<_>=std::env::args().skip(1).collect();
    assert_eq!(key.len(),3,"usage: show FIELD ORBIT SIGN");

    let p:usize=key[0].parse().unwrap();
    for i in 0..4 {
        let csv=std::fs::read_to_string(format!("p{p}_{i:02b}.csv")).unwrap();
        for line in csv.lines().skip(1) {
            let row:Vec<_>=line.split(',').collect();
            if row[..2]==key[1..] {
                println!("p={p} orbit={}{} (a,b,c)=({},{},{}) order={}",row[0],row[1],row[2],row[3],row[4],row[5]);
                println!("plane   {}",format_terms(row[6],true));
                println!("hyper   {}",format_terms(row[7],false));
                return;
            }
        }
    }
    panic!("unknown field, orbit or sign");
}
