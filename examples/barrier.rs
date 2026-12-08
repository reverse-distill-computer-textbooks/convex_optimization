//! Trace the LP central path with bisection and check independent analytic invariants.
fn center(c: [f64;2], t: f64) -> Option<[f64;2]> {
    if !t.is_finite() || t<=0.0 || c.iter().any(|x| !x.is_finite()) {return None;}
    let s=t*(c[0]-c[1]).abs();
    if !s.is_finite() {return None;}
    let (mut low,mut high)=(0.0,0.5);
    for _ in 0..64 {
        let u=(low+high)/2.0;
        if s*u*(1.0-u)+2.0*u-1.0>0.0 {high=u;} else {low=u;}
    }
    let u=(low+high)/2.0;
    Some(if c[0]>=c[1] {[u,1.0-u]} else {[1.0-u,u]})
}

fn verify(c: [f64;2], t: f64) -> f64 {
    let [x0,x1]=center(c,t).unwrap();
    assert!(x0.min(x1)>0.0 && (x0+x1-1.0).abs()<2e-14);
    let s=t*(c[0]-c[1]).abs();
    let root=2.0/(2.0+s+s.hypot(2.0));
    assert!((x0.min(x1)-root).abs()<2e-14);
    let lambda=[1.0/(t*x0),1.0/(t*x1)];
    let n0=lambda[0]-c[0];
    let n1=lambda[1]-c[1];
    assert!((n0-n1).abs()<1e-12);
    assert!((x0*lambda[0]-1.0/t).abs()<2e-14 && (x1*lambda[1]-1.0/t).abs()<2e-14);
    let nu=n0.max(n1);
    let primal=c[0]*x0+c[1]*x1;
    let optimum=c[0].min(c[1]);
    assert!(optimum+nu>=-2e-14 && primal>=optimum-2e-14);
    assert!((primal+nu-2.0/t).abs()<1e-12);
    primal
}

fn main() {
    let mut count=0;
    for a in -4..=4 {
        for b in -4..=4 {
            let c=[f64::from(a),f64::from(b)];
            let mut previous=f64::INFINITY;
            for t in [0.125,0.25,0.5,1.0,2.0,4.0,16.0,64.0] {
                let cost=verify(c,t);
                assert!(cost<=previous+2e-14);
                previous=cost;
                count+=1;
            }
        }
    }
    assert_eq!(center([3.0,3.0],16.0),Some([0.5,0.5]));
    assert!(center([0.0,1.0],0.0).is_none());
    println!("{count} path points with feasibility, closed-form and dual-gap checks; two edge checks passed");
}
