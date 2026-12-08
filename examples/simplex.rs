//! Project onto a simplex using a sorted prefix and check against an exact support search.
fn project(v: &[f64], mass: f64) -> Option<(Vec<f64>, f64)> {
    if v.is_empty() || !mass.is_finite() || mass <= 0.0 || v.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let mut sorted = v.to_vec();
    sorted.sort_by(|a,b| b.total_cmp(a));
    let mut prefix = 0.0;
    let mut threshold = None;
    for (i,value) in sorted.into_iter().enumerate() {
        prefix += value;
        let candidate = (prefix - mass) / (i + 1) as f64;
        if value <= candidate { break; }
        threshold = Some(candidate);
    }
    let theta = threshold?;
    Some((v.iter().map(|x| (x - theta).max(0.0)).collect(), theta))
}

fn exhaustive(v: &[i32], mass: i32) -> Vec<f64> {
    for mask in 1_usize..(1 << v.len()) {
        let active = |i| mask & (1_usize << i) != 0;
        let k = mask.count_ones() as i32;
        let numerator = v.iter().enumerate().filter(|(i,_)| active(*i))
            .map(|(_,a)| *a).sum::<i32>() - mass;
        let offsets = v.iter().map(|a| k*a - numerator);
        if offsets.clone().enumerate().all(|(i,q)| (q > 0) == active(i)) {
            return offsets.map(|q| f64::from(q.max(0))/f64::from(k)).collect();
        }
    }
    unreachable!("no feasible support")
}

fn main() {
    let mut cases = 0;
    for n in 1..=5 {
        for mut seed in 0..5_i32.pow(n) {
            let v: Vec<_> = (0..n).map(|_| { let a = seed%5-2; seed/=5; a }).collect();
            let vals: Vec<_> = v.iter().map(|&a| f64::from(a)).collect();
            for mass in 1..=3 {
                let (x,theta) = project(&vals,f64::from(mass)).unwrap();
                let expected = exhaustive(&v,mass);
                assert!((x.iter().sum::<f64>() - f64::from(mass)).abs() < 2e-13);
                for ((a,z),e) in vals.iter().zip(x).zip(expected) {
                    let mu = (theta-a).max(0.0);
                    assert!(z >= 0.0);
                    assert!((z-a+theta-mu).abs() < 2e-13);
                    assert!(z*mu < 2e-13 && (z-e).abs() < 2e-13);
                }
                cases += 1;
            }
        }
    }
    assert_eq!(project(&[1.0,0.0,-1.0],1.0), Some((vec![1.0,0.0,0.0],0.0)));
    assert!(project(&[],1.0).is_none() && project(&[2.0],0.0).is_none());
    assert!(project(&[f64::NAN],1.0).is_none());
    println!("{cases} oracle and KKT checks, one threshold tie, three input guards passed");
}
