# Python program to generate efficient Rust finite field code for Montgomery-friendly prime modulus, on a 32 or 64-bit processor
# Uses Montgomery representation. Uses unsaturated radix
# 
# This script generates code for Montgomery-friendly primes of the form c.2^f-1 (of particular interest to isogeny-based crypto)
#
# The script requires the addchain utility in the path - see https://github.com/mmcloughlin/addchain 
#
# How to use. 
# Simply execute this program: python3 monty.py 64 ED500. Output code is written to file field.c
#
# The modulus can either be entered directly, or derived from the hard-wired name of an elliptic curve - see below
# Mike Scott 22nd November 2026
#

# Some default settings

cyclesorsecs=True # use a cpu cycle counter, otherwise just provide timings
karatsuba=False # default setting
formatted=True # pretty up the final output
inline=True # consider encouraging inlining
scale=1 # set to 10 or 100 for faster timing loops. Default to 1
makepublic=False # Make functions public
PSCR=True # Power Side Channel Resistant conditional moves and swaps
little_endian=False # For use by modimp and modexp input/output from byte array

import sys
import subprocess
import os

# workaround for addchain bug
def remove_unused() :
    # get all tokens
    fin = open("inv.acc")
    words = fin.read().split()
    fin.close()
    #print(words)
    found=False

    #strip out some stuff
    for i in range(0,len(words)) :
        words[i]=words[i].replace('2*','')
        for char in words[i] :
            if char in "()":
                words[i]=words[i].replace(char,'')
    #print(words)

    #remove operators
    while ("=" in words) :
        words.remove("=")
    while ("+" in words) :
        words.remove("+")
    while ("<<" in words) :
        words.remove("<<")
    while ("return" in words) :
        words.remove("return")
    #print(words)

    #remove numbers
    i=0
    while (True) :
        if words[i].isdigit() :
            words.remove(words[i])
        else :
            i+=1
        if i>=len(words) : 
            break

    #print(words)

    #only variables left?
    #find those that occur only once
    unused=[]
    for i in range(0,len(words)) :
        var=words[i]
        times=words.count(var)
        if words.count(var) == 1 :
            found=True
            unused.append(var)

    #print(unused)

    #remove them
    fin = open("inv.acc","rt")
    fout = open("myinv.acc","wt")
    for line in fin :
        index=line.index(' ')
        subs=line[0:index]
        dont=False
        for i in range(0,len(unused)) :
            if subs==unused[i] :
                dont=True;
        if dont :
            continue
        fout.write(line)
    fin.close()
    fout.close()

    os.remove("inv.acc")
    os.rename("myinv.acc","inv.acc")

    return found

def bits(n) :
    b=0
    m=n
    while m!=0 :
        b+=1
        m>>=1
    return b

# gcd
def gcd(x, y):
    a = x
    b = y
    while b != 0:
        a, b = b, a % b
    return a

# inverse mod prime p
def inverse(a, p) :
    n = p
    x = a % n
    if x == 0:
        return x
    kn = n
    if x < 0:
        x += n
    if gcd(x, n) != 1:
        return 0
    a = 1
    la = 0
    while x > 1:
        q, r = divmod(n, x)
        t = la - a * q
        la = a
        a = t
        n = x
        x = r
    if a < 0:
        a += kn
    return a

# get Montgomery R
def getR(n) :
    m=n//base
    if n%base!=0 :
        m+=1
    R=2**(m*base)
    return R

# convert to radix array
def makebig(p,base,N) :
    pw=[]
    i=0
    b=2**base
    tp=p
    while i<N :
        pw.append(tp%b)
        tp=tp>>base
        i=i+1
    return pw

#conditional add of p
def caddp() :
    str=""
    str+="\tn.w[0]-=((1 as SPINT)<<e)&(carry as SPINT);\n"
    str+="\tn.w[{}]+=((0x{:x} as SPINT)<<e)&(carry as SPINT);\n".format(N-1,topword)
    return str

#add p
def addp() :
    str=""
    str+="\tn.w[0]-=(1 as SPINT)<<e;\n"
    str+="\tn.w[{}]+=(0x{:x} as SPINT)<<e;\n".format(N-1,topword)
    return str


#subtract p
def subp() :
    str=""
    str+="\tn.w[0]+=(1 as SPINT)<<e;\n"
    str+="\tn.w[{}]-=(0x{:x} as SPINT)<<e;\n".format(N-1,topword)
    return str

#propagate carries
def prop(n,base) :
    str="//propagate carries\n"
    str+="#[allow(unused_variables)]\n"
    str+="#[inline]\n"
    str+="fn prop(n: &mut Fp) -> SPINT{\n"
    str+="\tlet mask=((1 as SPINT)<<{})-1;\n".format(base)
    str+="\tlet mut carry=(n.w[0] as SSPINT)>>{};\n".format(base)
    str+="\tn.w[0]&=mask;\n"
    str+="\tfor i in 1..{} {{\n".format(N-1)
    str+="\t\tcarry += n.w[i] as SSPINT;\n"
    str+="\t\tn.w[i] = (carry as SPINT) & mask;\n"
    str+="\t\tcarry>>={};\n".format(base)
    str+="\t}\n"
    str+="\tn.w[{}]+=carry as SPINT;\n".format(N-1)
    str+="\tn.g=1;\n"
    str+="\treturn ((n.w[{}] as SSPINT)>>{}) as SPINT;\n}}\n".format(N-1,WL-1)
    return str

#final subtract
def modfsb(n,base) : 
    str="//Montgomery final subtract\n"
    str+="//returns 1 if in range, else 0\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modfsb(n: &mut Fp) -> usize {\n"
    str+="\tmodfix(n);\n"
    str+="\tlet e=0;\n"
    str+=subp()
    str+="\tlet carry=prop(n);\n"
    str+=caddp()
    str+="\tprop(n);\n"
    str+="\tn.e=0;\n"
    str+="\treturn (carry&1) as usize;\n}\n"
    return str

#modular addition
def modadd(n,base) :
    str="//Modular addition - can be used in all cases - reduce less than 2p\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modadd(b: &Fp,n: &mut Fp) {\n"
    str+="\tlet e=b.e.max(n.e);\n"
    for i in range(0,N) :
        str+="\tn.w[{}]=n.w[{}]+b.w[{}];\n".format(i,i,i)
    str+="\tn.g+=b.g;\n"
    str+="\tif n.g>{} {{\n".format(gmax)
    str+="\t\tprop(n);\n" 
    str+="\t}\n"
    str+="\tn.e=e+1;\n"
    str+="\t if n.e>{} {{".format(emax)
    str+="\t\tmodfix(n);\n"
    str+="\t}\n"
    str+="\treturn;\n}\n"
    return str

#modular subtraction
def modsub(n,base) :
    str="//Modular subtraction - can be used in all cases - reduce less than 2p\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modsub(b: &Fp,n: &mut Fp) {\n"
    str+="\tlet e=b.e.max(n.e);\n"
    
    for i in range(0,N) :
        str+="\tn.w[{}]=n.w[{}]-b.w[{}];\n".format(i,i,i)
    
    str+=addp()
    str+="\tprop(n);\n" 
    str+="\tn.e=e+1;\n"
    str+="\t if n.e>{} {{".format(emax)
    str+="\t\tmodfix(n);\n"
    str+="\t}\n"
    str+="\treturn;\n}\n"
    return str

#modular negation
def modneg(n,base) :
    str="//Modular negation\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modneg(n: &mut Fp) {\n"
    str+="let e=n.e;\n"
    for i in range(0,N) :
        str+="\tn.w[{}]=(0 as SPINT)-n.w[{}];\n".format(i,i)
    str+=addp()
    str+="\tprop(n);\n"
    str+="\tn.e=e;\n"
    str+="\treturn;\n}\n"
    return str

# add column of partial products from multiplication on way up
def getZMU(str,i) :
    first=True
    global maxnum

    if karatsuba :
        if i==0 :
            str+="\tlet mut u=d0; t += u;"
        else :
            str+="\tu+=d{}; t+=u;".format(i)
            for m in range(i,int(i/2),-1) :
                str+=" t+=((   (  (c.w[{}]-c.w[{}]) as SSPINT)  as SDPINT) * ((b.w[{}]-b.w[{}]) as SSPINT) as SDPINT) as DPINT; ".format(m,i - m, i - m, m)
        return str

    k=0
    while (k<=i) :
        if first :
            str+="\tt+=(c.w[{}] as DPINT)*(b.w[{}] as DPINT);".format(k,i-k)
            first=False
        else :
            str+=" t+=(c.w[{}] as DPINT)*(b.w[{}] as DPINT);".format(k,i-k)
        k+=1
    return str

# add column of partial products from multiplication on way down
def getZMD(str,i) :

    if karatsuba :
        str+="\tu-=d{}; t+=u; ".format(i - N)
        for m in range(N-1,int(i/2),-1) :
            str+="t+=((((c.w[{}]-c.w[{}]) as SSPINT) as SDPINT) * ((b.w[{}]-b.w[{}]) as SSPINT) as SDPINT) as DPINT; ".format(m, i - m, i - m, m)
        return str

    first=True
    k=i-(N-1)
    while (k<=N-1) :
        if first :
            first=False
            str+="\tt+=(c.w[{}] as DPINT)*(b.w[{}] as DPINT);".format(k,i-k)
        else :
            str+=" t+=(c.w[{}] as DPINT)*(b.w[{}] as DPINT);".format(k,i-k)
        k+=1
    return str

# add column of partial products from squaring on way up
def getZSU(str,i) :
    first=True
    k=0
    j=i
    hap=False
    while k<j :
        hap=True
        if first :
            str+="\ttot=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(k,i-k)
            first=False
        else :
            str+=" tot+=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(k,i-k)
        k+=1
        j-=1
    if hap:
        str+=" tot*=2;"
    if i%2==0:
        if first :
            str+="\ttot=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(int(i/2),int(i/2))
        else :
            str+=" tot+=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(int(i/2),int(i/2))
    if i==0 :
        str+=" t=tot;"
    else :
        str+=" t+=tot; "
    return str

# add column of partial products from squaring on way down
def getZSD(str,i) :
    first=True
    k=i-(N-1)
    j=N
    hap=False
    while k<i-k :
        hap=True
        if first :
            str+="\ttot=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(k,i-k)
            first=False
        else :
            str+=" tot+=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(k,i-k)
        k+=1
        j-=1
    if hap :
        str+=" tot*=2;"
    if i%2==0:
        if first :
            str+="\ttot=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(int(i/2),int(i/2))
        else :
            str+=" tot+=(c.w[{}] as DPINT)*(c.w[{}] as DPINT);".format(int(i/2),int(i/2))
    str+=" t+=tot; "
    return str

# process ppw[i] element, where i is index of the prime p, j is index of v
# do a double-shift instead of a multiply if possible
# Add in q for appearance of negative v (maybe need to add in q again for such every appearance?)
# try to accumulate contributions in single-precision if possible

def mul_process(i,j,str) :
    if i==N-1 :
        str+=" t+=(v{} as DPINT)*(p{} as DPINT); ".format(j,i)
    return str

def sqr_process(i,j,str) :
    if i==N-1 :
        str+=" t+=(v{} as DPINT)*(p{} as DPINT); ".format(j,i)
    return str

# reduce from <e.p to <2.p
def modfix(n) :
    mask=(1<<base)-1
    xcess=N*base-n
    str="// Modular multiplication by one\n"
    str+="#[allow(dead_code)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modfix(c: &mut Fp) {\n"

# Barrett/Dhem method
    str+="\tlet p{}={} as SPINT;\n".format(N-1,hex(topword))
    str+="\tlet r=0x{:x} as SPINT;\n".format((2**(n+base))//p)
    str+="\tif c.g>1 {\n"
    str+="\t\tprop(c);\n"
    str+="\t}\n"
    str+="\tlet t=c.w[{}];\n".format(N-1)
    str+="\t\n//Barrett-Dhem reduction\n"
    str+="\tlet h = t>>{};\n".format((n-WL)%base)
    str+="\tlet q=(((h as DPINT)*(r as DPINT))>>{}) as SPINT;\n".format(WL)  

    str+="\tc.w[0]+=q;\n"
    str+="\tc.w[{}]-=q*p{};\n".format(N-1,N-1)

    str+="\tprop(c);\n"
    str+="\tc.e=1;\n"
    str+="\treturn;\n}\n"
    return str

def modmli(n,base) :
    mask=(1<<base)-1
    xcess=N*base-n
    str="// Modular multiplication by an integer, c=c*b mod 2p\n"
    str+="#[allow(dead_code)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modmli(b: usize,c: &mut Fp) {\n"

# Barrett/Dhem method
    str+="\tlet p{}={} as SPINT;\n".format(N-1,hex(topword))
    str+="\tlet mask=((1 as SPINT)<<{})-1;\n".format(base)
    str+="\tlet mut t=0 as DPINT;\n"
    str+="\tlet r=0x{:x} as SPINT;\n".format((2**(n+base))//p)
    for i in range(0,N-1) :
        str+="\tt+=(c.w[{}] as DPINT)*(b as DPINT); ".format(i)
        str+="c.w[{}]=(t as SPINT) & mask; t=t>>{};\n".format(i,base)
    str+="\tt+=(c.w[{}] as DPINT)*(b as DPINT); ".format(N-1)
    str+="c.w[{}]=t as SPINT;\n".format(N-1)
    str+="\t\n//Barrett-Dhem reduction\n"
    str+="\tlet h = (t>>{}) as SPINT;\n".format((n-WL)%base)
    str+="\tlet q=(((h as DPINT)*(r as DPINT))>>{}) as SPINT;\n".format(WL)  

    str+="\tc.w[0]+=q;\n"
    str+="\tc.w[{}]-=q*p{};\n".format(N-1,N-1)

    str+="\tprop(c);\n"
    str+="\tc.e=1;\n"
    str+="\treturn;\n}\n"
    return str

# modular multiplication, modulo p. Exploits 0 digits in p.
# Note that allowing inlining gives significant speed-up
def modmul(n,base) :
    mask=(1<<base)-1

    str="// Modular multiplication, c=c*b mod 2p\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modmul(b: &Fp,c: &mut Fp) {\n"

    str+="\tlet mut t = 0 as DPINT;\n"
    if karatsuba :
        for i in range(0,N) :
            str+="\tlet d{}=(c.w[{}] as DPINT)*(b.w[{}] as DPINT);\n".format(i, i, i)

    str+="\tlet p{}={} as SPINT;\n".format(N-1,hex(topword))
    str+="\tlet q=(1 as SPINT)<<{}; // q is unsaturated radix \n".format(base)
    str+="\tlet mask=(q-1) as SPINT;\n"

    str=getZMU(str,0)
    
    str+=" let v0=((t as SPINT) & mask) as SPINT;"
    str+=" t>>={};\n".format(base)
    str=getZMU(str,1)

    for i in range(1,N) :
        k=1
        str=mul_process(i,0,str)
        while k<i :
            str=mul_process(i-k,k,str)
            k+=1

        str+=" let v{}=((t as SPINT) & mask) as SPINT; ".format(i)
        str+=" t>>={};\n".format(base)
        if i<N-1 :
            str= getZMU(str,i+1)
     
    str=getZMD(str,N)

    for i in range(N,2*N-1) :
        k=i-(N-1) 
        while k<=N-1 :
            str=mul_process(i-k,k,str)
            k+=1
        if i==2*N-1 :
            break
        str+=" c.w[{}]=((t as SPINT) & mask) as SPINT; ".format(i-N)
        str+=" t>>={};\n".format(base)
        if i<=2*N-3 :
            str=getZMD(str,i+1)

    str+="\tc.w[{}] = t as SPINT;\n".format(N-1)
    str+="\tc.e=1;\n"
    str+="\tc.g=1;\n"
    str+="\treturn;\n}\n"
    return str

# modular squaring
# Note that allowing inlining gives significant speed-up
def modsqr(n,base) :
    mask=(1<<base)-1

    str="// Modular squaring, c=a*a  mod 2p\n"
    str+="#[allow(unused_variables)]\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modsqr(c: &mut Fp) {\n"

    str+="\tlet mut t:DPINT;\n"
    str+="\tlet mut tot:DPINT;\n"
    str+="\tlet p{}={} as SPINT;\n".format(N-1,hex(topword))

    str+="\tlet q=(1 as SPINT)<<{}; // q is unsaturated radix \n".format(base)
    str+="\tlet mask=(q-1) as SPINT;\n"
    str=getZSU(str,0)

    str+=" let v0=((t as SPINT) & mask) as SPINT;"
    str+=" t>>={};\n".format(base)
    
    str=getZSU(str,1)

    for i in range(1,N) :
        k=1
        str=sqr_process(i,0,str)
        while k<i :
            str=sqr_process(i-k,k,str)
            k+=1
        str+=" let v{}=((t as SPINT) & mask) as SPINT;".format(i)
        str+=" t>>={};\n".format(base)
        if i<N-1 :
            str= getZSU(str,i+1)
     
    str=getZSD(str,N)

    for i in range(N,2*N-1) :
        k=i-(N-1) 
        while k<=N-1 :
            str=sqr_process(i-k,k,str)
            k+=1
        if i==2*N-1 :
            break
        str+=" c.w[{}]=((t as SPINT) & mask) as SPINT; ".format(i-N)
        str+=" t>>={};\n".format(base)
        if i<=2*N-3 :
            str=getZSD(str,i+1)

    str+="\tc.w[{}] = t as SPINT;\n".format(N-1)
    str+="\tc.e=1;\n"
    str+="\tc.g=1;\n"
    str+="\treturn;\n}\n"
    return str

def modcpy() :
    str="//copy\n"
    if inline :
        str+="#[inline]\n"
    if makepublic :
        str+="pub "
    str+="fn modcpy(a: &Fp,c: &mut Fp) {\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\tc.w[i]=a.w[i];\n"
    str+="\t}\n"
    str+="\tc.e=a.e;c.g=a.g;\n"
    str+="\treturn;\n}\n"
    return str

def modnsqr() :
    str="//square n times\n"
    if makepublic :
        str+="pub "
    str+="fn modnsqr(a:&mut Fp,n: isize) {\n"
    str+="\tfor _i in 0..n {\n"
    str+="\t\tmodsqr(a);\n"
    str+="\t}\n"
    str+="}\n"
    return str

# uses https://github.com/mmcloughlin/addchain to create addition chain
def modpro() :
    f=open('ac.txt')
    lines=f.readlines()
    info=lines[0].split()
    ntmps=len(info)-1
    str="//Calculate progenitor\n"
    if makepublic :
        str+="pub "
    str+="fn modpro(w: &Fp,r: &mut Fp) {\n"
    str+="\tlet mut x = modnew(0);\n"
    str+="\tlet mut z = modnew(0);\n"
    for i in range(0,ntmps) :
        str+="\tlet mut t{}=modnew(0);\n".format(i)   
    str+="\tmodcpy(w,&mut x);\n"
    for i in range(1,len(lines)) :
        info=lines[i].split()
        if info[0]=="double" :
            if info[1]!=info[2] :
                str+="\tmodcpy(&{},&mut {});\n".format(info[2],info[1])
            str+="\tmodsqr(&mut {});\n".format(info[1])
        if info[0]=="add" :
            if info[2]==info[1] :
                str+="\tmodmul(&{},&mut {});\n".format(info[3],info[1])
            if info[3]==info[1] :
                str+="\tmodmul(&{},&mut {});\n".format(info[2],info[1])
            if info[2]!=info[1] and info[3]!=info[1] :
                str+="\tmodcpy(&{},&mut {});\n".format(info[2],info[1])
                str+="\tmodmul(&{},&mut {});\n".format(info[3],info[1])
        if info[0]=="shift" :
            if info[2]!=info[1] :
                str+="\tmodcpy(&{},&mut {});\n".format(info[2],info[1])
            str+="\tmodnsqr(&mut {},{});\n".format(info[1],int(info[3]))
    str+="\tmodcpy(&z,r);\n"
    str+="\treturn;\n}\n"
    f.close()
    return str

def modinv() :
    str="//calculate inverse, provide progenitor h if available\n"
    if makepublic :
        str+="pub "
    str+="fn modinv(h: Option<&Fp>,z: &mut Fp) {\n"
    str+="\tlet mut s=modnew(0);\n"
    str+="\tlet mut t=modnew(0);\n"
    str+="\tif let Some(hint) = h {\n"
    str+="\t\tmodcpy(&hint,&mut t);\n"
    str+="\t} else {\n"
    str+="\t\tmodpro(&z,&mut t);\n"
    str+="\t}\n"
    str+="\tmodcpy(&z,&mut s);\n"

    str+="\tmodnsqr(&mut t,{});\n".format(2)
    str+="\tmodcpy(&t,z);\n"
    str+="\tmodmul(&s,z);\n"
    str+="\treturn;\n}\n"
    return str

def modqr() :
    str="//Test for quadratic residue \n"
    if makepublic :
        str+="pub "
    str+="fn modqr(h: Option<&Fp>,x: &Fp) -> usize {\n"
    str+="\tlet mut r=modnew(0);\n"
    str+="\tif let Some(hint) = h {\n"
    str+="\t\tmodcpy(&hint,&mut r);\n"
    str+="\t} else {\n"
    str+="\t\tmodpro(&x,&mut r);\n"
    str+="\t}\n" 
    str+="\tmodsqr(&mut r);\n"
    str+="\tmodmul(&x,&mut r);\n"
    str+="\treturn modis1(&r) | modis0(x) ;\n}\n"
    return str

def modsqrt() :
    str="//Modular square root, provide progenitor h if available, NULL if not\n"
    if makepublic :
        str+="pub "
    str+="fn modsqrt(h: Option<&Fp>,x: &mut Fp) {\n"

    str+="\tlet mut y=modnew(0);\n"
    str+="\tlet mut s=modnew(0);\n"
    str+="\tif let Some(hint) = h {\n"
    str+="\t\tmodcpy(&hint,&mut y);\n"
    str+="\t} else {\n"
    str+="\t\tmodpro(&x,&mut y);\n"
    str+="\t}\n"
    str+="\tmodcpy(&x,&mut s);\n"
    str+="\tmodmul(&y,&mut s);\n"
    str+="\tmodcpy(&s,x);\n"
    str+="\treturn;\n}\n"
    return str

def modis1(n,base) :
    str="//is unity?\n"
    if makepublic :
        str+="pub "
    str+="fn modis1(a: &Fp) -> usize {\n"
    str+="\tlet mut c: Fp=modnew(0);\n"
    str+="\tlet mut d=0 as usize;\n"
    str+="\tmodcpy(a,&mut c);\n"
    str+="\tredc(&mut c);\n"
    str+="\tfor i in 1..{} {{\n".format(N)
    str+="\t\td|=c.w[i] as usize;\n\t}\n"
    str+="\tlet c0=c.w[0] as usize;\n"
    str+="\tlet mut w=((d-1)&((c0^1)-1)) >> {};\n".format(base)
    str+="\tw=w^(w-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str  

def modis0(n,base) :
    str="//is zero?\n"
    if makepublic :
        str+="pub "
    str+="fn modis0(a: &Fp) -> usize {\n"
    str+="\tlet mut c: Fp=modnew(0);\n"
    str+="\tlet mut d=0 as usize;\n"
    str+="\tmodcpy(a,&mut c);\n"
    str+="\tredc(&mut c);\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\td|=c.w[i] as usize;\n\t}\n"
    str+="\tlet mut w=(d-1)>>{};\n".format(base)
    str+="\tw=w^(w-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str    

def modltn() :
    str="//is lexically less than?\n"
    if makepublic :
        str+="pub "
    str+="fn modltn(a: &Fp,b: &Fp) -> usize {\n"
    str+="\tlet mut c: Fp=modnew(0);\n"
    str+="\tlet mut d: Fp=modnew(0);\n"
    str+="\tmodcpy(a,&mut c);\n"
    str+="\tredc(&mut c);\n"
    str+="\tmodcpy(b,&mut d);\n"
    str+="\tredc(&mut d);\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\tc.w[i]-=d.w[i];\n\t}\n"
    str+="\treturn (prop(&mut c)&1) as usize;\n"
    str+="}\n"
    return str

def modnew() :
    str="// construct new \n"
    if makepublic :
        str+="pub "
    str+="fn modnew(x: usize) -> Fp {\n"
    str+="\tlet mut a:Fp = Fp {e:0,g:1,w:[x as SPINT,"
    for i in range(1,N-1) :
        str+="0,"
    str+="0]};\n"
    str+="\tif x>0 {\n"
    str+="\t\tnres(&mut a);\n"
    str+="\t}\n"
    str+="\treturn a;\n}\n"
    return str

def modzer() :
    str="//set to zero\n"
    if makepublic :
        str+="pub "
    str+="fn modzer(a: &mut Fp) {\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\ta.w[i]=0;\n"
    str+="\t}\n"
    str+="\ta.e=0; a.g=1;\n"
    str+="\treturn;\n}\n"
    return str

def modone() :
    str="//set to one\n"
    if makepublic :
        str+="pub "
    str+="fn modone(a: &mut Fp) {\n"
    str+="\ta.w[0]=1 as SPINT;\n"
    str+="\tfor i in 1..{} {{\n".format(N)
    str+="\t\ta.w[i]=0;\n"
    str+="\t}\n"
    str+="\ta.e=0; a.g=1;\n"
    str+="\tnres(a);\n"
    str+="\treturn;\n}\n"
    return str

def modint() :
    str="//set to integer\n"
    if makepublic :
        str+="pub "
    str+="fn modint(x: usize,a: &mut Fp) {\n"
    str+="\ta.w[0]=x as SPINT;\n"
    str+="\tfor i in 1..{} {{\n".format(N)
    str+="\t\ta.w[i]=0;\n"
    str+="\t}\n"
    str+="\ta.e=0; a.g=1;\n"
    str+="\tnres(a);\n"
    str+="\treturn;\n}\n"
    return str

# convert to Montgomery nresidue form
def nres(n,base) :
    str="//Convert n to n-residue form, n=nres(m) \n"
    if makepublic :
        str+="pub "
    str+="fn nres(n: &mut Fp) {\n"
    str+="\tlet c: Fp = Fp {e:0,g:1,w:["
    for i in range(0,N-1) :
        str+=hex(cw[i])
        str+=","
    str+=hex(cw[N-1])
    str+="]};\n"
    str+="\tmodmul(&c,n);\n"
    str+="\treturn;\n}\n"
    return str 

#convert back from Montgomery to integer form
def redc(n,base) :
    str="//Convert m back to normal form, m=redc(n) \n"
    if makepublic :
        str+="pub "
    str+="fn redc(m: &mut Fp) {\n"
    str+="\tlet mut c:Fp = Fp {e:0,g:1,w:[1,"
    for i in range(1,N-1) :
        str+="0,"
    str+="0]};\n"
    str+="\tc.w[0]=1;\n"
    str+="\tmodmul(&c,m);\n"
    str+="\tmodfsb(m);\n"
    str+="\treturn;\n}\n"
    return str 

#conditional swap -  see Santos and Scott eprint 2025
def modcsw() :
    str="//conditional swap g and f if d=1\n"
    str+="#[inline(never)]\n"
    if makepublic :
        str+="pub "
    str+="fn modcsw(b: usize,g: &mut Fp,f: &mut Fp) {\n"
    if PSCR :
        str+="\tlet bb = b as SPINT;\n"
        str+="\tstatic mut R:SPINT=0;\n"
        str+="\tlet w:SPINT;\n"
        str+="\tunsafe {\n"
        if WL==32 :
            str+="\t\tR+=0x5aa5a55a;\n"
        if WL==64 :
            str+="\t\tR+=0x3cc3c33c5aa5a55a;\n"
        str+="\t\tw=R;\n"
        str+="}\n"
        str+="\t\tlet c0=(!bb)&(w+1);\n"
        str+="\t\tlet c1=bb+w;\n"
        str+="\tfor i in 0..{} {{\n".format(N)
        str+="\t\tlet s=g.w[i];\n"
        str+="\t\tlet t=f.w[i];\n"
        str+="\t\tlet v=w*(t+s);\n"
        str+="\t\tunsafe{core::ptr::write_volatile(&mut f.w[i],c0*t+c1*s);}\n"
        str+="\t\tf.w[i]-=v;\n"
        str+="\t\tunsafe{core::ptr::write_volatile(&mut g.w[i],c0*s+c1*t);}\n"
        str+="\t\tg.w[i]-=v;\n\t}\n"
    else :
        str+="\tlet mask = -b as SPINT;\n"
        str+="\tfor i in 0..{} {{\n".format(N)
        str+="\t\tlet delta=(g.w[i]^f.w[i])&mask;\n"
        str+="\t\tg.w[i]^=delta;\n"
        str+="\t\tf.w[i]^=delta;\n"    
        str+="\t}\n"
    str+="\tlet emax = g.e.max(f.e);\n"
    str+="\tlet gmax = g.g.max(f.g);\n"
    str+="\tg.e=emax; f.e=emax;\n"
    str+="\tg.g=gmax; f.g=gmax;\n"
    str+="\treturn;\n}\n"
    return str

#conditional move
def modcmv() :
    str="//conditional move g to f if d=1\n"
    str+="#[inline(never)]\n"
    if makepublic :
        str+="pub "
    str+="fn modcmv(b: usize,g: &Fp,f: &mut Fp) {\n"
    if PSCR :
        str+="\tstatic mut R:SPINT=0;\n"
        str+="\tlet w:SPINT;\n"
        str+="\tunsafe {\n"
        if WL==32 :
            str+="\t\tR+=0x5aa5a55a;\n"
        if WL==64 :
            str+="\t\tR+=0x3cc3c33c5aa5a55a;\n"
        str+="\t\tw=R;\n"
        str+="}\n"
        str+="\tlet bb = b as SPINT;\n"
        str+="\t\tlet c0=(!bb)&(w+1);\n"
        str+="\t\tlet c1=bb+w;\n"
        str+="\tfor i in 0..{} {{\n".format(N)
        str+="\t\tlet s=g.w[i];\n"
        str+="\t\tlet t=f.w[i];\n"
        str+="\t\tunsafe{core::ptr::write_volatile(&mut f.w[i],c0*t+c1*s);}\n"
        str+="\t\tf.w[i]-=w*(t+s);\n\t}\n"
    else :
        str+="\tlet mask = -b as SPINT;\n"
        str+="\tfor i in 0..{} {{\n".format(N)
        str+="\t\tlet delta=(g.w[i]^f.w[i])&mask;\n"
        str+="\t\tf.w[i]^=delta;\n"    
        str+="\t}\n"
    str+="\tlet emax = g.e.max(f.e);\n"
    str+="\tlet gmax = g.g.max(f.g);\n"
    str+="\tf.e=emax;\n" 
    str+="\tf.g=gmax;\n" 
    str+="\treturn;\n}\n"
    return str

#shift left
def modshl(n,base) :
    mask=(1<<base)-1
    str="//shift left by less than a word\n"
    if makepublic :
        str+="pub "
    str+="fn modshl(n: isize,a: &mut Fp) {\n"
    str+="\ta.w[{}-1]=((a.w[{}-1]<<n)) + (a.w[{}-2]>>({}-n));\n".format(N,N,N,base)
    str+="\tfor i in (1..{}-1).rev() {{\n".format(N)
    str+="\t\ta.w[i]=((a.w[i]<<n)&0x{:x}) + (a.w[i-1]>>({}-n));\n\t}}\n".format(mask,base)
    str+="\ta.w[0]=(a.w[0]<<n)&0x{:x};\n".format(mask)
    str+="\ta.e+=1;\n"
    str+="\treturn;\n}\n"
    return str 

#shift right
def modshr(n,base) :
    mask=(1<<base)-1
    str="//shift right by less than a word. Return shifted out part\n"
    if makepublic :
        str+="pub "
    str+="fn modshr(n: isize,a: &mut Fp) -> isize {\n"
    str+="\tlet r=a.w[0]&((1<<n)-1);\n"
    str+="\tfor i in 0..{}-1 {{\n".format(N)
    str+="\t\ta.w[i]=(a.w[i]>>n) + ((a.w[i+1]<<({}-n))&0x{:x});\n\t}}\n".format(base,mask)
    str+="\ta.w[{}-1]=a.w[{}-1]>>n;\n".format(N,N)
    str+="\treturn r as isize;\n}\n"
    return str


#divide by 2
def modhaf(n,base) :
    str="//divide by 2. Shift right 1 bit (or add p and shift right one bit)\n"
    if makepublic :
        str+="pub "
    str+="fn modhaf(n: &mut Fp) {\n"
    str+="\tlet mut t: Fp=modnew(0);\n"
    str+="\tlet e=0;\n"
    str+="\tprop(n);\n"
    str+="\tmodcpy(n,&mut t);\n"
    str+="\tlet lsb=modshr(1,&mut t) as usize;\n"
    str+=addp();
    str+="\tprop(n);\n" 
    str+="\tmodshr(1,n);\n"
    str+="\tmodcmv(1-lsb,&t,n);\n"
    str+="}\n"
    return str

#set a=2^r
def mod2r() :
    str="//set a= 2^r\n"
    if makepublic :
        str+="pub "
    str+="fn mod2r(r:usize, a: &mut Fp) {\n"
    str+="\tlet n=r/{};\n".format(base)
    str+="\tlet m=r%{};\n".format(base)    
    str+="\tmodzer(a);\n"
    str+="\tif r>={}*8 {{\n".format(Nbytes)
    str+="\t\treturn;\n\t}\n"
    str+="\ta.w[n]=1;\n"
    str+="\ta.w[n] <<= m;\n"
    str+="\tnres(a);\n}\n"
    return str

#export to byte array
def modexp() :
    str="//export to byte array\n"
    if makepublic :
        str+="pub "
    str+="fn modexp(a: &Fp,b: &mut [u8]) {\n"
    str+="\tlet mut c: Fp=modnew(0);\n"
    str+="\tmodcpy(a,&mut c);\n"
    str+="\tredc(&mut c);\n"
    if little_endian :
        str+="\tfor i in 0..{} {{\n".format(Nbytes)
    else :
        str+="\tfor i in (0..{}).rev() {{\n".format(Nbytes)
    str+="\t\tb[i]=(c.w[0]&0xff) as u8;\n"
    str+="\t\tmodshr(8,&mut c);\n\t}\n"
    str+="\treturn;\n}\n"
    return str 

#import from byte array
def modimp() :
    str="//import from byte array\n"
    if makepublic :
        str+="pub "
    str+="fn modimp(b: &[u8], a: &mut Fp) -> usize {\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\ta.w[i]=0;\n\t}\n"
    if little_endian :
        str+="\tfor i in (0..{}).rev() {{\n".format(Nbytes)
    else :
        str+="\tfor i in 0..{} {{\n".format(Nbytes)
    str+="\t\tmodshl(8,a);\n"
    str+="\t\ta.w[0]+=b[i] as SPINT;\n\t}\n"
    str+="\tlet res=modfsb(a);\n"
    str+="\tnres(a);\n"
    str+="\treturn res;\n}\n"
    return str 

#get sign (parity)
def modsign() :
    str="//determine sign\n"
    if makepublic :
        str+="pub "
    str+="fn modsign(a: &Fp) -> usize {\n"
    str+="\tlet mut c:Fp=modnew(0);\n"
    str+="\tmodcpy(a,&mut c);\n"
    str+="\tredc(&mut c);\n"
    str+="\treturn (c.w[0]%2) as usize;\n}\n"
    return str 

#compare for equality
def modcmp() :
    str="//return true if equal\n"
    if makepublic :
        str+="pub "
    str+="fn modcmp(a: &Fp,b: &Fp) -> usize {\n"
    str+="\tlet mut c:Fp=modnew(0);\n"
    str+="\tlet mut d:Fp=modnew(0);\n"
    str+="\tlet mut eq=usize::MAX;\n"
    str+="\tmodcpy(a,&mut c); redc(&mut c);\n"
    str+="\tmodcpy(b,&mut d); redc(&mut d);\n"
    str+="\tfor i in 0..{} {{\n".format(N)
    str+="\t\teq&=(((c.w[i]^d.w[i])-1)>>{}) as usize;\n\t}}\n".format(base)
# the ending here is to obscure the return value from compiler. Could be other than 0 or 1.
    str+="\tlet mut w=eq^(eq-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str 

# for timings
def time_modmul(n,base,ra,rb) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rap=makebig(ra,base,N)
    rbp=makebig(rb,base,N)
    str="pub fn time_modmul() {\n"
    str+="\tlet mut x=modnew(0);\n"
    str+="\tlet mut y=modnew(0);\n"
    str+="\tlet mut z=modnew(0);\n"

    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rap[i]))
    str+="\n\t"
    for i in range(0,N) :
        str+="y.w[{}]={}; ".format(i,hex(rbp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;y.e=0;y.g=1;\n"

    str+="\tnres(&mut x);\n"
    str+="\tnres(&mut y);\n"
    if cyclesorsecs:
        str+="\tunsafe {\n"
        str+="\tlet pre = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet begin = Instant::now();\n"
    str+="\tfor _i in 0..{} {{\n".format(100000//scale)
    str+="\t\tfor _j in 0..200 {\n"
    str+="\t\t\tmodcpy(&x,&mut z);\n"
    str+="\t\t\tmodmul(&y,&mut z);\n"
    str+="\t\t\tmodcpy(&z,&mut y);\n"
    str+="\t\t\tmodmul(&x,&mut y);\n"    
    str+="\t\t\tmodcpy(&y,&mut x);\n"
    str+="\t\t\tmodmul(&z,&mut x);\n"    
    str+="\t\t\tmodcpy(&x,&mut z);\n"
    str+="\t\t\tmodmul(&y,&mut z);\n"    
    str+="\t\t\tmodcpy(&z,&mut y);\n"
    str+="\t\t\tmodmul(&x,&mut y);\n"    
    str+="\t\t}\n"
    str+="\t}\n"
    if cyclesorsecs:
        str+="\tlet post = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet elapsed = begin.elapsed();\n"
    str+="\tlet dur = (elapsed.as_secs() * 1_000_000_000) + (elapsed.subsec_nanos()) as u64;\n"
    str+="\tredc(&mut z);\n"
    if cyclesorsecs:
        str+='\tprintln!("modmul check 0x{{:x}} Clock cycles= {{}} Nanosecs= {{}}",(z.w[0] as i32)&0xFFFFFF,((post-pre)/{}),dur/{});\n'.format(100000000//scale,100000000//scale)
        str+="\t}\n"
    else :
        str+='\tprintln!("modmul check 0x{{:x}} Nanosecs= {{}}",(z.w[0] as i32)&0xFFFFFF,dur/{});\n'.format(100000000//scale)

    str+="\treturn;\n}\n"
    return str

def time_modsqr(n,base,r) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="pub fn time_modsqr() {\n"
    str+="\tlet mut x=modnew(0);\n"
    str+="\tlet mut z=modnew(0);\n"

    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;\n"

    str+="\tnres(&mut x);\n"
    if cyclesorsecs:
        str+="\tunsafe {\n"
        str+="\tlet pre = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet begin = Instant::now();\n"
    str+="\tfor _i in 0..{} {{\n".format(100000//scale)
    str+="\t\tfor _j in 0..500 {\n"
    str+="\t\t\tmodcpy(&x,&mut z);\n"
    str+="\t\t\tmodsqr(&mut z);\n"
    str+="\t\t\tmodcpy(&z,&mut x);\n"
    str+="\t\t\tmodsqr(&mut x);\n"
    str+="\t\t}\n"
    str+="\t}\n"
    if cyclesorsecs:
        str+="\tlet post = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet elapsed = begin.elapsed();\n"
    str+="\tlet dur = (elapsed.as_secs() * 1_000_000_000) + (elapsed.subsec_nanos()) as u64;\n"
    str+="\tredc(&mut z);\n"
    if cyclesorsecs:
        str+='\tprintln!("modsqr check 0x{{:x}} Clock cycles= {{}} Nanosecs= {{}}",(z.w[0] as i32)&0xFFFFFF,((post-pre)/{}),dur/{});\n'.format(100000000//scale,100000000//scale)
        str+="\t}\n"
    else :
        str+='\tprintln!("modsqr check 0x{{:x}} Nanosecs= {{}}",(z.w[0] as i32)&0xFFFFFF,dur/{});\n'.format(100000000//scale)
    str+="\treturn;\n}\n"
    return str

def time_modinv(n,base,r) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="pub fn time_modinv() {\n"
    str+="\tlet mut x=modnew(0);\n"
    str+="\tlet mut z=modnew(0);\n"

    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;\n"

    str+="\tnres(&mut x);\n"
    if cyclesorsecs:
        str+="\tunsafe {\n"
        str+="\tlet pre = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet begin = Instant::now();\n"
    str+="\tfor _i in 0..{} {{\n".format(50000//scale)
    str+="\t\tmodcpy(&x,&mut z);\n"
    str+="\t\tmodinv(None,&mut z);\n"
    str+="\t\tmodcpy(&z,&mut x);\n"
    str+="\t\tmodinv(None,&mut x);\n"
    str+="\t}\n"
    if cyclesorsecs:
        str+="\tlet post = std::arch::x86_64::_rdtsc();\n"
    str+="\tlet elapsed = begin.elapsed();\n"
    str+="\tlet dur = (elapsed.as_secs() * 1_000_000_000) + (elapsed.subsec_nanos()) as u64;\n"
    str+="\tredc(&mut z);\n"
    if cyclesorsecs:
        str+='\tprintln!("modinv check 0x{{:x}} Clock cycles= {{}} Nanosecs= {{}}",(z.w[0] as i32)&0xFFFFFF,((post-pre)/{}),dur/{});\n'.format(100000//scale,100000//scale)
        str+="\t}\n"
    else :
        str+='\tprintln!("modinv check 0x{{:x}} Microsecs= {{}}",(z.w[0] as i32)&0xFFFFFF,dur/{});\n'.format(100000//scale)

    str+="\treturn;\n}\n"
    return str

def main() :
    str="fn main() {\n"
    str+='\tprintln!("Rust Code generated from command line : python {} {} {}");\n'.format(sys.argv[0], sys.argv[1], sys.argv[2])
    str+='\tprintln!("Timing some functions - please wait");\n'

    str+="\ttime_modmul();\n"
    str+="\ttime_modsqr();\n"
    str+="\ttime_modinv();\n"
    str+="}\n"
    return str

if len(sys.argv)!=3 :
    print("Syntax error")
    print("Valid syntax - python monty_rust.py <word length> <prime> OR <prime> OR <prime expression>")
    print("For example - python monty_rust.py 64 ED500")
    print("For example - python monty_rust.py 64 27*2**500-1")
    exit(2)

WL=int(sys.argv[1])
if WL != 32 and WL !=64 :
    print("Only 32 and 64-bit word lengths supported")
    exit(2)

prime=sys.argv[2]
p=0
base=0


# Note that number base MUST be less than wordlength WL (unsaturated).
# The radix for an n-bit prime is 2^base where base is usually 62 or 61.
# The radix must be low enough so that the sum of L 2^(2*base) double length integers does not encroach on the sign bit, 
# that is bits(L)+2*base<2*WL, where L=n/base (rounded up) is the number of limbs in the number representation. But 
# at the same time radix should be high enough to minimize L. An underused top digit allows for lazy reduction.

limit=2*WL
if karatsuba :
    limit=2*WL-1

if WL!=64 :
    inline=False

# More named primes can be added here
MAXRADIX=0
### Start of user editable area

# SQISIGN primes

if prime=="ED324" :
    p=3*2**324-1
    if WL==64 :
        MAXRADIX=59

if prime=="ED500" :
    p=27*2**500-1
    if WL==64 :
        MAXRADIX=59

if prime=="ED664" :
    p=17*2**664-1

# MIKE primes

if prime=="MIKE_FAST_1" :
    p=633*2**308-1
    if WL==64 :
        MAXRADIX=59 # might be worth reducing this to allow faster modadds while still satisfying minimum depth requirement of implementation

if prime=="MIKE_FAST_3" :
    p=593*2**474-1
    if WL==64 :
        MAXRADIX=60

if prime=="MIKE_FAST_5" :
    p=317*2**628-1
    if WL==64 :
        MAXRADIX=60

if prime=="MIKE_CONSERVATIVE_1" :
    p=117*2**374-1
    if WL==64 :
        MAXRADIX=59

if prime=="MIKE_CONSERVATIVE_3" :
    p=77*2**566-1
    if WL==64 :
        MAXRADIX=60

if prime=="MIKE_CONSERVATIVE_5" :
    p=41*2**758-1
    if WL==64 :
        MAXRADIX=60

MINDEPTH=6   #recommended minimum number of consecutive modadd/subs that can impact a field element before program termination or absorption by modmul/sqr, or internally forced reset
if WL==32 :
    MINDEPTH=3

### End of user editable area

if MAXRADIX==0 :
    if WL==64 :
        MAXRADIX=62
    if WL==32 :
        MAXRADIX=30

if p==0 :
    if not prime[0].isdigit() :
        print("This named prime not supported")
        exit(2)
    else :
        p=eval(prime)

n=p.bit_length() 
if n<120 or pow(3,p-1,p)!=1 :
    print("Not a sensible modulus, too small or not a prime")
    exit(2)

f=0
c=p+1
while c%2 == 0:
    f+=1
    c//=2
if c>=2048 :
    print("Not a suitable Montgomery-friendly prime")
    exit(2)

base=MAXRADIX  
while True :
    N=(n//base)+1
    b=2**base
    if (N+1)*b*b>=2**limit : # Note that the accumulated partial products must not exceed the double precision limit. 
        print("Limbs= ",N," radix= ",base," overflow, decreasing radix")
        base-=1
        continue
    xcess=base-(n%base)
    emax=(xcess//2)
    if emax<MINDEPTH :
        print("N= ",N," radix= ",base," emax too small= ",emax, " decreasing radix")
        base-=1
        continue
    topword=c*2**(f%base)  # must not be split across limbs
    if n%base < c.bit_length() :
        print("N= ",N," radix= ",base, "n%base= ",n%base, " bits(c)= ",c.bit_length(), " decreasing radix")
        base-=1
        continue
    if topword.bit_length()+emax>base :  # must not overflow when shifted left
        print("N= ",N," radix= ",base, "topword too big= ",hex(topword), " decreasing radix")
        base-=1
        continue
    break


# All elements must be < 2^emax.p (recall Montgomery reduction requires any product to be < p.R)
# All limbs must be less than gmax.b

# use any excess to support very fast modular addition
# Now we have decided on N and radix, we can use tighter bound
# But also - lazy addition of two limbs must not impact sign bit 
gmax=1
while N*(gmax+1)*(gmax+1)*b*b +2**WL+b*topword < 2**limit and 2*(gmax+1)*(b-1) < 2**(WL-1) :
    gmax+=1

print("Maximum depth= ",emax);
print("Number of limbs= ",N)
print("radix= ",base)
print("excess= ",xcess)
print("Top word= ",hex(topword))
print("gmax= ",gmax)

if N>9 :
    inline=False


# find biggest power of 2 which divides p-1

PE=(p-1-2)//4  # exponent for use in inversion, QR check, and for square roots
cline="addchain search {} > inv.acc".format(PE)
subprocess.call(cline, shell=True)
if remove_unused() :
    print("Problem in addchain - unused variables need to be removed")
subprocess.call("addchain gen inv.acc > ac.txt", shell=True)
os.remove("inv.acc")

# get number of bytes for export
Nbytes=n//8
if (n%8)!=0 :
    Nbytes+=1

print("Prime is of length",n,"bits. Chosen radix is",base,"bits, using",N,"limbs with excess of",xcess,"bits")
if karatsuba :
    print("Using Karatsuba for modmul")
else : 
    print("Using standard Comba for modmul")

# get Montgomery modulus R
R=getR(n)

# represent Montgomery constant to given radix
c=(R*R)%p              # Montgomery constant
cw=makebig(c,base,N)

from contextlib import redirect_stdout

print("For correctness compare check value against that generated by C timing code")

# Note that the accumulated partial products must not exceed the double precision limit. 
# If NOT using karatsuba this limit can be 2**(2*WL), otherwise 2**(2*WL-1)
# If NOT using karatsuba use unsigned integer types to store limbs, otherwise use signed types

import random
modulus=p
random.seed(42)
ra=random.randint(0,modulus-1)
rb=random.randint(0,modulus-1)
rs=random.randint(0,modulus-1)
ri=random.randint(0,modulus-1)
with open('time.rs', 'w') as f:
    with redirect_stdout(f):
        print("use std::time::Instant;")
        print("pub type SPINT = u{};".format(WL))
        print("pub type SSPINT = i{};".format(WL))
        print("pub type DPINT = u{};".format(2*WL))
        print("pub type SDPINT = i{};".format(2*WL))
        print("#[derive(Copy, Clone)]\n")
        print("struct Fp {{e:usize,g:usize,w:[SPINT; {}]}}\n".format(N))
        print(prop(n,base))
        print(modfix(n))
        print(modfsb(n,base))
        print(modmli(n,base))
        print(modmul(n,base))
        print(modsqr(n,base))
        print(modnew())
        print(modcpy())
        print(modnsqr())
        print(modpro())
        print(modinv())
        print(nres(n,base))
        print(redc(n,base))
        print(time_modmul(n,base,ra,rb))
        print(time_modsqr(n,base,rs))
        print(time_modinv(n,base,ri))
        print(main())

f.close()

subprocess.call("rustc -C opt-level=3 -C target-cpu=native time.rs", shell=True)
print("For timings run ./time")

fname='field.rs'

# output code in final form
with open(fname, 'w') as f:
    with redirect_stdout(f):
        print("\n//Automatically generated modular arithmetic Rust code")
        print("//Command line : python {} {} {}".format(sys.argv[0], sys.argv[1], sys.argv[2]))
        print("//Python Script by Mike Scott (Technology Innovation Institute, UAE, 2025)\n")
        if makepublic :
            print("pub type SPINT = u{};".format(WL))
            print("pub type SSPINT = i{};".format(WL))
            print("pub type DPINT = u{};".format(2*WL))
            print("pub type SDPINT = i{};".format(2*WL))

        else :
            print("type SPINT = u{};".format(WL))
            print("type SSPINT = i{};".format(WL))
            print("type DPINT = u{};".format(2*WL))
            print("type SDPINT = i{};".format(2*WL))
        print("#[derive(Copy, Clone)]\n")
        print("struct Fp {{e:usize,g:usize,w:[SPINT; {}]}}\n".format(N))
        print(prop(n,base))
        print(modfix(n))
        print(modfsb(n,base))
        print(modadd(n,base))
        print(modsub(n,base))
        print(modneg(n,base))
        #if trin>0 :
        print(modmli(n,base))
        #else :
        #    print(dummymodmli(n,base))
        print(modmul(n,base))
        print(modsqr(n,base))
        print(modcpy())
        print(modnsqr())
        print(modpro())
        print(modinv())
        print(nres(n,base))
        print(redc(n,base))
        print(modis1(n,base))
        print(modis0(n,base))
        print(modltn())
        print(modnew())
        print(modzer())
        print(modone())
        print(modint())
        print(modqr())
        print(modcmv())
        print(modcsw())
        print(modsqrt())
        print(modshl(n,base))
        print(modshr(n,base))
        print(modhaf(n,base))
        print(mod2r())
        print(modexp())
        print(modimp())
        print(modsign())
        print(modcmp())
        if makepublic :
            print("pub const NLIMBS: usize = {};".format(N))
            print("pub const RADIX: usize = {};".format(base))
            print("pub const NBITS: usize = {};".format(n))
            print("pub const NBYTES: usize = {};".format(Nbytes))
            print("pub const PMOD8: usize = {};\n".format(p%8))
            print("pub const MERSENNE: bool = false;")
            print("pub const MONTGOMERY: bool = true;\n")
        else :
            print("const NLIMBS: usize = {};".format(N))
            print("const RADIX: usize = {};".format(base))
            print("const NBITS: usize = {};".format(n))
            print("const NBYTES: usize = {};".format(Nbytes))
            print("const MERSENNE: bool = false;")
            print("const PMOD8: usize = {};\n".format(p%8))
            print("const MONTGOMERY: bool = true;\n")
f.close()

os.remove("ac.txt")  # tidy up addchain left-overs

if formatted :
    subprocess.call("rustfmt field.rs", shell=True)

print("field code is in field.rs")

sys.exit(base)
