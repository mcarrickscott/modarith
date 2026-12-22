#![allow(dead_code)]
//
// Rust Fp2 functions
// M.Scott 2026
//
// To compile:-
// rustc -O fp2.rs

// run monty_rust.py script for chosen modulus
// This code assumes modulus is prime = 3 mod 4

/*** Insert automatically generated code for modulus field.rs here ***/



/*** End of automatically generated code ***/

#[derive(Copy, Clone)]
struct Fp2 {
    a: Fp,
    b: Fp,
}

impl Fp2 {
// constructors
    const fn new() -> Fp2 {
        Fp2 {
            a: Fp{e:0,g:1,w:[0;NLIMBS]},    
            b: Fp{e:0,g:1,w:[0;NLIMBS]}
        }
    }

    fn zero(&mut self) {
        modzer(&mut self.a);
        modzer(&mut self.b);
    }

    fn new_ints(x: usize,y: usize) -> Fp2 {
        let mut f = Fp2::new();
        modint(x,&mut f.a);
        modint(y,&mut f.b);
        f
    }

    fn new_fps(x: &Fp ,y: &Fp) -> Fp2 {
        let mut f = Fp2::new();
        modcpy(x,&mut f.a);
        modcpy(y,&mut f.b);
        f
    }

    fn new_bigs(x: &Fp ,y: &Fp) -> Fp2 {
        let mut f = Fp2::new();
        modcpy(x,&mut f.a); nres(&mut f.a);
        modcpy(y,&mut f.b); nres(&mut f.b);
        f
    }

    fn new_fp(x: &Fp) -> Fp2 {
        let mut f = Fp2::new();
        modcpy(x,&mut f.a);
        modzer(&mut f.b);
        f
    }

    fn new_big(x: &Fp) -> Fp2 {
        let mut f = Fp2::new();
        modcpy(x,&mut f.a); nres(&mut f.a);
        modzer(&mut f.b);
        f
    }

    fn new_copy(x: &Fp2) -> Fp2 {
        let mut f = Fp2::new();
        modcpy(&x.a,&mut f.a);
        modcpy(&x.b,&mut f.b);
        f
    }

// test self=0 ? 
    fn is0(&self) -> usize {
        modis0(&self.a) & modis0(&self.b)
    }

    fn is1(&self) -> usize {
        modis1(&self.a) & modis0(&self.b)
    }
// test self less than y
    fn ltn(&self,y: Fp2) -> usize
    {
        let m=modltn(&self.b,&y.b);
        let n=modcmp(&self.b,&y.b);
        let w=modltn(&self.a,&y.a);
        return m|(n&w);
    }

    fn export(&self,x: &mut [u8],y: &mut[u8]) {
        modexp(&self.a,x);
        modexp(&self.b,y);
    }

    fn import(&mut self,x: &[u8],y: &[u8]) {
        modimp(x,&mut self.a);
        modimp(y,&mut self.b);
    }

    fn cmp(&self,x: &Fp2) -> usize {
        modcmp(&self.a,&x.a) & modcmp(&self.b,&x.b)
    }

    fn cmv(&mut self,d: usize,x:&Fp2) {
        modcmv(d,&x.a,&mut self.a);
        modcmv(d,&x.b,&mut self.b);
    }

    fn csw(&mut self,d: usize,x:&mut Fp2) {
        modcsw(d,&mut x.a,&mut self.a);
        modcsw(d,&mut x.b,&mut self.b);
    }

    fn real(&self) -> Fp {
        let mut r: Fp = modnew(0);
        modcpy(&self.a,&mut r);
        return r;
    }

    fn imag(&self) -> Fp {
        let mut i: Fp = modnew(0);
        modcpy(&self.b,&mut i);
        return i;
    }

    fn copy(&mut self,x:&Fp2) {
        modcpy(&x.a,&mut self.a);
        modcpy(&x.b,&mut self.b);
    }

    fn sign(&self) -> usize {
        let p1=modsign(&self.a);
        let p2=modsign(&self.b);
        let u=modis0(&self.a);
        return p1^((p1^p2)&(u as usize));
    }

    fn neg(&mut self) {
        modneg(&mut self.a);
        modneg(&mut self.b);
    }

    fn conj(&mut self) {
        modneg(&mut self.b);
    }

    fn half(&mut self) {
        modhaf(&mut self.a);
        modhaf(&mut self.b);
    }

    fn times_i(&mut self) {
        let mut t: Fp = modnew(0);
        modcpy(&self.b,&mut t);
        modneg(&mut t);
        modcpy(&self.a,&mut self.b);
        modcpy(&t,&mut self.a);
    }

    fn size(&self) -> Fp {
        let mut w1: Fp = modnew(0);
        let mut w2: Fp = modnew(0);    

        modcpy(&self.a,&mut w1); modsqr(&mut w1);
        modcpy(&self.b,&mut w2); modsqr(&mut w2);
        modadd(&w1,&mut w2);
        return w2;
    }

    fn add(&mut self,x: &Fp2) {
        modadd(&x.a,&mut self.a);
        modadd(&x.b,&mut self.b);
    } 
    
    fn dbl(&mut self) {
        let x=Fp2::new_copy(&self);
        self.add(&x);
    }    
    
    fn sub(&mut self,x: &Fp2) {
        modsub(&x.a,&mut self.a);
        modsub(&x.b,&mut self.b);
    }    
 
    fn rsub(&mut self,x: &Fp2) {
        self.neg();
        self.add(x);
    }  

    fn imul(&mut self,x: usize) {
        modmli(x,&mut self.a);
        modmli(x,&mut self.b);
    }

    fn pmul(&mut self,x: &Fp) {
        modmul(x,&mut self.a);
        modmul(x,&mut self.b);
    }

    fn sqr(&mut self) {
        let mut c: Fp = modnew(0);    
        let mut d: Fp = modnew(0);
        modcpy(&self.a,&mut c); modadd(&self.a,&mut c);
        modcpy(&self.a,&mut d); modadd(&self.b,&mut d);
        modsub(&self.b,&mut self.a);
        modmul(&d,&mut self.a);
        modmul(&c,&mut self.b);
    }

// NOTE: faster "lazy" method would apply if prime modulus were not "shaped", as is the case for pairings.
// But here it is shaped
    fn mul(&mut self,y: &Fp2) {
        let mut c: Fp = modnew(0);    
        let mut d: Fp = modnew(0);
        let mut f: Fp = modnew(0);
        modcpy(&self.a,&mut c); modmul(&y.a,&mut c);
        modcpy(&self.b,&mut d); modmul(&y.b,&mut d);
        modcpy(&y.a,&mut f); modadd(&y.b,&mut f);
        modadd(&self.a,&mut self.b);
        modcpy(&c,&mut self.a); modsub(&d,&mut self.a);
        modadd(&d,&mut c);
        modmul(&f,&mut self.b);
        modsub(&c,&mut self.b);
    }

    fn inv(&mut self,h:Option<&Fp>) {
        let mut w1: Fp = modnew(0);    
        let mut w2: Fp = modnew(0);
        modcpy(&self.a,&mut w1); modsqr(&mut w1);
        modcpy(&self.b,&mut w2); modsqr(&mut w2);
        modadd(&w2,&mut w1);
        modinv(h,&mut w1);
        modmul(&w1,&mut self.a);
        modneg(&mut w1);
        modmul(&w1,&mut self.b);
    }

    fn qr(&self,h:Option<&Fp>) -> usize {
        let mut w1: Fp = modnew(0);    
        let mut w2: Fp = modnew(0);
        modcpy(&self.a,&mut w1); modsqr(&mut w1);
        modcpy(&self.b,&mut w2); modsqr(&mut w2);    
        modadd(&w2,&mut w1);
        return modqr(h,&w1);
    }

    fn sqrt(&mut self,h:Option<&Fp>) {
        let mut w1: Fp = modnew(0);    
        let mut w2: Fp = modnew(0);
        let mut w3: Fp = modnew(0);    
        let mut w4: Fp = modnew(0);
        let mut hint: Fp = modnew(0);
        if (self.is0() | self.is1())==1 {
           return;
        }
        modcpy(&self.a,&mut w1); modsqr(&mut w1);
        modcpy(&self.b,&mut w2); modsqr(&mut w2);    
        modadd(&w2,&mut w1);
        modsqrt(h,&mut w1);         // sqrt(a^2+b^2)  - could make use of an input hint to avoid exp!
        modcpy(&self.a,&mut w2); modadd(&w1,&mut w2);
        modhaf(&mut w2);

        modcpy(&self.b,&mut w1);
        modhaf(&mut w1);

        modpro(&w2,&mut hint);
        let qr=modqr(Some(&hint),&w2) as usize;

        modcpy(&hint,&mut w3); modneg(&mut w3);
        modcpy(&w2,&mut w4); modneg(&mut w4);

        modcmv(1-qr,&w4,&mut w2);
        modcmv(1-qr,&w3,&mut hint);

        modcpy(&w2,&mut self.a); modsqrt(Some(&hint),&mut self.a);
        modcpy(&w2,&mut w3); modinv(Some(&hint),&mut w3);
        modmul(&self.a,&mut w3);
        modcpy(&w3,&mut self.b); modmul(&w1,&mut self.b);
        modcpy(&self.a,&mut w4);

        modcmv(1-qr,&self.b,&mut self.a);
        modcmv(1-qr,&w4,&mut self.b);

        let sgn=self.sign();
        let mut nz=Fp2::new_copy(&self);
        nz.neg();
        self.cmv(sgn,&nz);
    }
}

// ------------------------------------

// Give it a good work out

fn printhex(array: &[u8]) {
    for i in 0..array.len() {
        print!("{:02X}", array[i])
    }
    println!("")
}

fn main() {
    if PMOD8 == 1 || PMOD8 == 5 {
    println!("The prime modulus must be 3 mod 4");
    return;
    }
    let mut buffr:[u8;NBYTES]=[0;NBYTES];
    let mut buffi:[u8;NBYTES]=[0;NBYTES]; 
    
    let mut x = Fp2::new_ints(0x18,0x34);
    let mut y = Fp2::new_ints(0x87,0x22);
    let mut z = Fp2::new();
    let mut w1 = Fp2::new();
    let mut w2 = Fp2::new();

    let mut hint: Fp = modnew(0);

    for _ in 0..1000 {
        w1.copy(&x); w1.add(&y);
        w2.copy(&x); w2.sub(&y);
        z.copy(&w1); z.mul(&w2); // z=(x+y)(x-y)
        let sgn1=z.sign();
        z.sqr();                 // z=[(x+y)(x-y)]^2

        let t=z.size();          // t=|x|
        modpro(&t,&mut hint);    // create a hint for z
        z.inv(Some(&hint));      // z=1/[(x+y)(x-y)]^2
        z.half();
        z.dbl();
    
        z.sqrt(None);            // z=1/[(x+y)(x-y)]
        z.inv(None);             // z=(x+y)(x-y)
        let sgn2=z.sign();
        if sgn1 != sgn2 {
            z.neg();             // wrong root
        }
        
        w1.copy(&y); w1.sqr();   // w1=y^2
        z.add(&w1);              // z=x^2
        w2.copy(&x); w2.sqr();
        if z.cmp(&w2)==1 {
            println!("passed 1");
        } else {
            println!("failed 1");
            return;
        }
        x.copy(&w1);
        y.copy(&z);

 // check for no overflow on modadds and modsubs
        for _ in 0..64 {
            x.add(&y);
        }
        for _ in 0..128 {
            x.sub(&y);
        }
        for _ in 0..64 {
            x.add(&y);
        }
        x.sub(&w1);
        if x.is0()==1 {
            println!("passed 2");
        } else {
            println!("failed 2");
            return;
        }
        x.copy(&w1);
    }
    z.export(&mut buffr,&mut buffi);
    printhex(&buffr);
    printhex(&buffi);
}
