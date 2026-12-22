# Python program to generate efficient C/C++ finite field code for Montgomery-friendly prime modulus, on a 32 or 64-bit processor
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

embedded=False  # If True then functions to start and stop a performance counter (cycles or micro-seconds) must be made available
                # If True no timing executable is created
cyclesorsecs=True     # if embedded, count cycles otherwise seconds
arduino=False   # set True if embedded and using arduino for timings
if arduino :    # If arduino, count microseconds
    cyclesorsecs=False 
compiler="gcc"  # gcc, clang or icx
cyclescounter=True # use Bernstein's cpu cycle counter, otherwise just provide timings
use_rdtsc=False # override cpucycle and use rdtsc directly, x86 only, for better comparison with other implementations
if use_rdtsc :
    cyclescounter=False
if cyclescounter :
    use_rdtsc=False
karatsuba=False # default setting
decoration=False # decorate function names to avoid name clashes
formatted=True # pretty up the final output
inline=True # consider encouraging inlining
allow_asr=True # Allow Arithmetic Shift Right. Maybe set to False to silence MISRA warnings
check=False # run cppcheck on the output
scale=1 # set to 10 or 100 for faster timing loops. Default to 1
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


#conditional add of 2^x*p
def caddp() :
    str=""
    str+="\tn->w[0]-=((spint)1<<e)&carry;\n"
    str+="\tn->w[{}]+=((spint)0x{:x}u<<e)&carry;\n".format(N-1,topword)
    return str

#add 2^x*p
def addp() :
    str=""
    str+="\tn->w[0]-=((spint)1<<e);\n"
    str+="\tn->w[{}]+=((spint)0x{:x}u<<e);\n".format(N-1,topword)
    return str

#subtract 2^x*p
def subp() :
    str=""
    str+="\tn->w[0]+=((spint)1<<e);\n"
    str+="\tn->w[{}]-=((spint)0x{:x}u<<e);\n".format(N-1,topword)
    return str

# Propagate carries. Modified to please MISRA requirements and clang bug
def prop(n) :
    str="//propagate carries\n"
    str+="static spint inline prop(fp *n) {\n"
    str+="\tint i;\n"
    str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)
    if not allow_asr :
        str+="\tspint cst=0x{:x}u;\n".format(((1<<base)-1)<<(WL-base))
        str+="\tspint carry=n->w[0]>>{}u;\n".format(base)
        str+="\tcarry+=((-(carry>>{}u))&cst);\n".format(WL-base-1)
    else :
        #str+="\tsspint carry=(sspint)n[0]>>{}u;\n".format(base)
        str+="\tsspint carry=(sspint)n->w[0];\n"
        str+="\tcarry>>={}u;\n".format(base)

    str+="\tn->w[0]&=mask;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N-1)
    if not allow_asr :
        str+="\t\tcarry += n->w[i];\n"
        str+="\t\tn->w[i] = carry & mask;\n"
        str+="\t\tcarry>>={}u;\n".format(base)
        str+="\t\tcarry+=((-(carry>>{}u))&cst);\n \n".format(WL-base-1)
    else :
        str+="\t\tcarry+=(sspint)n->w[i];\n"
        str+="\t\tn->w[i] = (spint)carry & mask;\n"
        str+="\t\tcarry>>={}u;\n".format(base)
    str+="\t}\n"
    str+="\tn->w[{}]+=(spint)carry;\n".format(N-1)
    str+="\tn->g=1;\n"
    str+="\treturn -((n->w[{}]>>1)>>{}u);\n}}\n".format(N-1,WL-2)
    return str

#final subtract
def modfsb(n) : 
    str="//Montgomery final subtract\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="int inline modfsb{}(fp *n) {{\n".format(DECOR)
    else :
        str+="int modfsb{}(fp *n) {{\n".format(DECOR)
    str+="\tspint carry;\n"
    str+="\tint e;\n"
    #str+="\tfp one;\n"
    #str+="\tmodone(&one);\n"
    str+="\tmodfix(n);   //multiple by one to reduce < 2p    \n"  
    str+="\te=0;    // to reduce < p    \n"
    str+=subp()
    str+="\tcarry=prop(n);\n"
    str+=caddp()
    str+="\t(void)prop(n);\n"
    str+="\tn->e=0;\n"
    str+="\treturn (int)(carry&1);\n"
    str+="}\n"
    #str+="\treturn;\n}\n"
    return str

#modular addition - may not look constant time, but is really. Calculations on e and g depend on worst-case assumptions, not on actual data being processed
def modadd(n) :
    str="//Modular addition - reduce less than 2^e.p\n"
    if makestatic :
        str+="static "
    if inline and makestatic :
        str+="void inline modadd{}(const fp *a,const fp *b,fp *n) {{\n".format(DECOR)
    else :
        str+="void modadd{}(const fp *a,const fp *b,fp *n) {{\n".format(DECOR)
    
    str+="\tint e = (a->e > b->e) ? a->e : b->e;\n"

    for i in range(0,N) :
        str+="\tn->w[{}]=a->w[{}]+b->w[{}];\n".format(i,i,i)

    str+="\tn->g=a->g+b->g;\n"
    str+="\tif (n->g>{}) {{\n".format(gmax)
    #str+="\tprintf(\"propagating\\n\");\n"
    str+="\t\t(void)prop(n);\n" 
    str+="\t}\n"

    str+="\tn->e=e+1;\n"

    str+="\t if (n->e>{}) {{".format(emax)
    str+="\t\tmodfix(n);\n"
    str+="\t}\n"
    
    str+="}\n"    
    return str


#modular subtraction -  - may not look constant time, but is really. Calculations on e and g depend on worst-case assumptions, not on actual data being processed
def modsub(n) :
    str="//Modular subtraction - reduce less than 2^e.p\n"
    str+="//HINT: if subtracting same element multiple times, consider negating it once and using modadds\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modsub{}(const fp *a,const fp *b,fp *n) {{\n".format(DECOR)
    else :
        str+="void modsub{}(const fp *a,const fp *b,fp *n) {{\n".format(DECOR)
    str+="\tint e = (a->e > b->e) ? a->e : b->e;\n"

    for i in range(0,N) :
        str+="\tn->w[{}]=a->w[{}]-b->w[{}];\n".format(i,i,i)

    str+=addp()
    str+="\t(void)prop(n);\n" 
    str+="\tn->e=e+1;\n"
    str+="\t if (n->e>{}) {{".format(emax)
    str+="\t\tmodfix(n);\n"
    str+="\t}\n"
    str+="}\n"
    return str

#modular negation
def modneg(n) :
    str="//Modular negation\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modneg{}(const fp *b,fp *n) {{\n".format(DECOR)
    else :
        str+="void modneg{}(const fp *b,fp *n) {{\n".format(DECOR)
    str+="\tint e=b->e;\n"

    for i in range(0,N) :
        str+="\tn->w[{}]=(spint)0-b->w[{}];\n".format(i,i)
    str+=addp()
 
    str+="\t(void)prop(n);\n" 
    str+="\tn->e=e;\n"
    str+="}\n"
    return str

# add column of partial products from multiplication on way up
def getZMU(str,i) :
    first=True

    if karatsuba :
        if i==0 :
            str+="\tu=d0; t = u;"
        else :
            str+="\tu+=d{}; t+=u;".format(i)
            for m in range(i,int(i/2),-1) :
                str+=" t+=(dpint)((sdpint)(sspint)(a->w[{}]-a->w[{}])*(sdpint)(sspint)(b->w[{}]-b->w[{}])); ".format(m,i - m, i - m, m)
        return str

    k=0
    while (k<=i) :
        if first :
            str+="\tt+=(dpint)a->w[{}]*b->w[{}];".format(k,i-k)
            first=False
        else :
            str+=" t+=(dpint)a->w[{}]*b->w[{}];".format(k,i-k)
        k+=1
    return str

# add column of partial products from multiplication on way down
def getZMD(str,i) :

    if karatsuba :
        str+="\tu-=d{}; t+=u; ".format(i - N)
        for m in range(N-1,int(i/2),-1) :
            str+="t+=(dpint)((sdpint)(sspint)(a->w[{}]-a->w[{}])*(sdpint)(sspint)(b->w[{}]-b->w[{}])); ".format(m, i - m, i - m, m)
        return str

    first=True
    k=i-(N-1)
    while (k<=N-1) :
        if first :
            first=False
            str+="\tt+=(dpint)a->w[{}]*b->w[{}];".format(k,i-k)
        else :
            str+=" t+=(dpint)a->w[{}]*b->w[{}];".format(k,i-k)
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
            str+="\ttot=(dpint)a->w[{}]*a->w[{}];".format(k,i-k)
            first=False
        else :
            str+=" tot+=(dpint)a->w[{}]*a->w[{}];".format(k,i-k)
        k+=1
        j-=1
    if hap:
        str+=" tot*=2;"
    if i%2==0:
        if first :
            str+="\ttot=(dpint)a->w[{}]*a->w[{}];".format(int(i/2),int(i/2))
        else :
            str+=" tot+=(dpint)a->w[{}]*a->w[{}];".format(int(i/2),int(i/2))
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
            str+="\ttot=(dpint)a->w[{}]*a->w[{}];".format(k,i-k)
            first=False
        else :
            str+=" tot+=(dpint)a->w[{}]*a->w[{}];".format(k,i-k)
        k+=1
        j-=1
    if hap :
        str+=" tot*=2;"
    if i%2==0:
        if first :
            str+="\ttot=(dpint)a->w[{}]*a->w[{}];".format(int(i/2),int(i/2))
        else :
            str+=" tot+=(dpint)a->w[{}]*a->w[{}];".format(int(i/2),int(i/2))
    str+=" t+=tot; "
    return str

# process ppw[i] element, where i is index of the prime p, j is index of v
# do a double-shift instead of a multiply if possible
# Add in q for appearance of negative v (maybe need to add in q again for such every appearance?)
# try to accumulate contributions in single-precision if possible

def mul_process(i,j,str) :
    if i==N-1 :
        str+=" t+=(dpint)v{}*(dpint)p{}; ".format(j,i)
    return str 

def sqr_process(i,j,str) :
    if i==N-1 :
        str+=" t+=(dpint)v{}*(dpint)p{}; ".format(j,i)
    return str 

# modular multiplication, modulo p. Exploits 0 digits in p.
# Note that allowing inlining gives significant speed-up
def modmul(n) :
    mask=(1<<base)-1
    str="// Modular multiplication, c=a*b mod 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modmul{}(const fp *a,const fp *b,fp *c) {{\n".format(DECOR)
    else :
        str+="void modmul{}(const fp *a,const fp *b,fp *c) {{\n".format(DECOR)

    str+="\tdpint t=0;\n"

    if karatsuba :
        str+="\tdpint u;\n"
        for i in range(0,N) :
            str+="\tdpint d{}=(dpint)a->w[{}]*(dpint)b->w[{}];\n".format(i, i, i)

    str+="\tspint p{}=0x{:x}u;\n".format(N-1,topword)
    str+="\tspint q=((spint)1<<{}u); // q is unsaturated radix \n".format(base)
    str+="\tspint mask=(spint)(q-(spint)1);\n"

    str=getZMU(str,0)
    
    str+=" spint v0=((spint)t & mask);"
    str+=" t>>={};\n".format(base)
    str=getZMU(str,1)

    for i in range(1,N) :
        k=1
        str=mul_process(i,0,str)
        while k<i :
            str=mul_process(i-k,k,str)
            k+=1
        str+=" spint v{}=((spint)t & mask); ".format(i)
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
        str+=" c->w[{}]=((spint)t & mask); ".format(i-N)
        str+=" t>>={};\n".format(base)
        if i<=2*N-3 :
            str=getZMD(str,i+1)

    str+="\tc->w[{}] = (spint)t;\n".format(N-1)
    str+="\tc->e=1;\n"
    str+="\tc->g=1;\n"
    str+="}\n"
    return str


# multiply by an integer
def modmli(n) :
    mask=(1<<base)-1
    xcess=N*base-n
    str="// Modular multiplication by an integer, c=a*b mod 2p\n"
    str+="// uses Barrett-Dhem reduction\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modmli{}(const fp *a,int b,fp *c) {{\n".format(DECOR)
    else :
        str+="void modmli{}(const fp *a,int b,fp *c) {{\n".format(DECOR)

# Barrett/Dhem method
    str+="\tspint p{}={}u;\n".format(N-1,hex(topword))
    str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)
    str+="\tdpint t=0;\n"
    str+="\tspint q,h,r=0x{:x};\n".format((2**(n+base))//p)
    for i in range(0,N-1) :
        str+="\tt+=(dpint)a->w[{}]*(dpint)b; ".format(i)
        str+="c->w[{}]=(spint)t & mask; t=t>>{}u;\n".format(i,base)
    str+="\tt+=(dpint)a->w[{}]*(dpint)b; ".format(N-1)
    str+="c->w[{}]=(spint)t;\n".format(N-1)
    str+="\t\n//Barrett-Dhem reduction\n"
    str+="\th = (spint)(t>>{}u);\n".format((n-WL)%base)
    str+="\tq=(spint)(((dpint)h*(dpint)r)>>{}u);\n".format(WL)  

    str+="\tc->w[0]+=q;\n"
    str+="\tc->w[{}]-=q*p{};\n".format(N-1,N-1)

    str+="\t(void)prop(c);\n"
    str+="\tc->e=1;\n"
    str+="}\n"
    return str

# reduce from <e.p to <2.p
def modfix(n) :
    mask=(1<<base)-1
    xcess=N*base-n
    str="// Modular multiplication by one\n"
    str+="// uses Barrett-Dhem reduction\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modfix{}(fp *c) {{\n".format(DECOR)
    else :
        str+="void modfix{}(fp *c) {{\n".format(DECOR)

# Barrett/Dhem method
    str+="\tspint p{}={}u;\n".format(N-1,hex(topword))
    str+="\tspint t,q,h,r=0x{:x};\n".format((2**(n+base))//p)
    str+="\tif (c->g>1) {\n"
    str+="\t\t(void)prop(c);\n"
    str+="\t}\n"
    str+="\tt=c->w[{}];\n".format(N-1)
    str+="\t\n//Barrett-Dhem reduction\n"
    str+="\th = t>>{}u;\n".format((n-WL)%base)
    str+="\tq=(spint)(((dpint)h*(dpint)r)>>{}u);\n".format(WL)  

    str+="\tc->w[0]+=q;\n"
    str+="\tc->w[{}]-=q*p{};\n".format(N-1,N-1)

    str+="\t(void)prop(c);\n"
    str+="\tc->e=1;\n"
    str+="}\n"
    return str

# modular squaring
# Note that allowing inlining gives significant speed-up
def modsqr(n) :
    mask=(1<<base)-1
    str="// Modular squaring, c=a*a  mod 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modsqr{}(const fp *a,fp *c) {{\n".format(DECOR)
    else :
        str+="void modsqr{}(const fp *a,fp *c) {{\n".format(DECOR)

    str+="\tdpint tot;\n"
    str+="\tdpint t=0;\n"
    str+="\tspint p{}=0x{:x}u;\n".format(N-1,topword)

    str+="\tspint q=((spint)1<<{}u); // q is unsaturated radix \n".format(base)
    str+="\tspint mask=(spint)(q-(spint)1);\n"
    str=getZSU(str,0)

    str+=" spint v0=((spint)t & mask);"
    str+=" t>>={};\n".format(base)
    
    str=getZSU(str,1)

    for i in range(1,N) :
        k=1
        str=sqr_process(i,0,str)
        while k<i :
            str=sqr_process(i-k,k,str)
            k+=1
        str+=" spint v{}=((spint)t & mask);".format(i)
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
        str+=" c->w[{}]=((spint)t & mask); ".format(i-N)
        str+=" t>>={};\n".format(base)
        if i<=2*N-3 :
            str=getZSD(str,i+1)
    str+="\tc->w[{}] = (spint)t;\n".format(N-1)
    str+="\tc->e=1;\n"
    str+="\tc->g=1;\n"
    str+="}\n"
    return str

def modcpy() :
    str="//copy\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modcpy{}(const fp *a,fp *c) {{\n".format(DECOR)
    else :
        str+="void modcpy{}(const fp *a,fp *c) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tc->w[i]=a->w[i];\n"
    str+="\t}\n"
    str+="\tc->e=a->e;c->g=a->g;\n"
    str+="}\n"
    return str

def modnsqr() :
    str="//square n times\n"
    if makestatic :
        str+="static "
    str+="void modnsqr{}(fp *a,int n) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<n;i++) {\n"
    str+="\t\tmodsqr{}(a,a);\n".format(DECOR)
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
    if makestatic :
        str+="static "
    str+="void modpro{}(const fp *w,fp *zp) {{\n".format(DECOR)
    str+="\tfp x,z;\n".format(N)

    for i in range(0,ntmps) :
        str+="\tfp t{};\n".format(i)  
 
    str+="\tmodcpy{}(w,&x);\n".format(DECOR)
    for i in range(1,len(lines)) :
        info=lines[i].split()
        if info[0]=="double" :
            str+="\tmodsqr{}(&{},&{});\n".format(DECOR,info[2],info[1])
        if info[0]=="add" :
            str+="\tmodmul{}(&{},&{},&{});\n".format(DECOR,info[2],info[3],info[1])
        if info[0]=="shift" :
            if info[1]!=info[2] :
                str+="\tmodcpy{}(&{},&{});\n".format(DECOR,info[2],info[1])
            str+="\tmodnsqr{}(&{},{});\n".format(DECOR,info[1],int(info[3]))
            #str+="\tfor (i=0;i<{};i++) {{\n".format(int(info[3]))
            #str+="\t\tmodsqr{}({},{});\n".format(DECOR,info[1],info[1])
            #str+="\t}\n"
    str+="\tmodcpy(&z,zp);\n"
    str+="}\n"

    f.close()
    return str

def modinv() :
    str="//calculate inverse, provide progenitor h if available\n"
    if makestatic :
        str+="static "
    str+="void modinv{}(const fp *x,const fp *h,fp *z) {{\n".format(DECOR)

    str+="\tfp s,t;\n".format(N)
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,&t);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodcpy{}(h,&t);\n".format(DECOR)
    str+="\t}\n"
    str+="\tmodcpy{}(x,&s);\n".format(DECOR)

    str+="\tmodnsqr{}(&t,{});\n".format(DECOR,2)
    #str+="\tfor (i=0;i<={};i++) {{\n".format(PM1D2)
    #str+="\t\tmodsqr{}(t,t);\n".format(DECOR)
    #str+="\t}\n"
    str+="\tmodmul{}(&s,&t,z);\n".format(DECOR)
    str+="}\n"
    return str

def modqr() :
    str="//Test for quadratic residue \n"
    if makestatic :
        str+="static "
    str+="int modqr{}(const fp *h,const fp *x) {{\n".format(DECOR)
    str+="\tfp r;\n".format(N)
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,&r);\n".format(DECOR)
    str+="\t\tmodsqr{}(&r,&r);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodsqr{}(h,&r);\n".format(DECOR)
    str+="\t}\n"
    str+="\tmodmul{}(&r,x,&r);\n".format(DECOR)

    str+="\treturn modis1{}(&r) | modis0{}(x);\n}}\n".format(DECOR,DECOR)
    return str

#modular square root
def modsqrt() :
    str="//Modular square root, provide progenitor h if available, NULL if not\n"
    if makestatic :
        str+="static "
    str+="void modsqrt{}(const fp *x,const fp *h,fp *r) {{\n".format(DECOR)

    str+="\tfp s;\n"
    str+="\tfp y;\n"
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,&y);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodcpy{}(h,&y);\n".format(DECOR)
    str+="\t}\n" 
    str+="\tmodmul{}(&y,x,&s);\n".format(DECOR)

    str+="\tmodcpy{}(&s,r);\n".format(DECOR)
    str+="}\n"
    return str

def modis1(n) :
    str="//is unity?\n"
    if makestatic :
        str+="static "
    str+="int modis1{}(const fp *a) {{\n".format(DECOR)
    str+="\tint i,w;\n"
    str+="\tfp c;\n".format(N)
    str+="\tspint c0;\n"
    str+="\tspint d=0;\n"
    str+="\tredc{}(a,&c);\n".format(DECOR)
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\td|=c.w[i];\n\t}\n"
    str+="\tc0=(spint)c.w[0];\n"
    str+="\tw=((d - (spint)1) & ((c0 ^ (spint)1) - (spint)1)) >>{}u\n;".format(base)
    str+="\tw=w^(w-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str

#test for zero
def modis0(n) :
    str="//is zero?\n"
    if makestatic :
        str+="static "
    str+="int modis0{}(const fp *a) {{\n".format(DECOR)
    str+="\tint i,w;\n"
    str+="\tfp c;\n".format(N)
    str+="\tspint d=0;\n"
    str+="\tredc{}(a,&c);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\td|=c.w[i];\n\t}\n"
    str+="\tw=(int)((d-(spint)1)>>{}u);\n".format(base)
    str+="\tw=w^(w-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str

#test for lexically less than
def modltn() :
    str="//is lexically less than?\n"
    if makestatic :
        str+="static "
    str+="int modltn{}(const fp *a,const fp *b) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfp c,d;\n".format(N,N)
    str+="\tredc{}(a,&c);\n".format(DECOR)
    str+="\tredc{}(b,&d);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tc.w[i]-=d.w[i];\n\t}\n"
    str+="\treturn prop(&c)&1;\n"
    str+="}\n"
    return str

#set to zero
def modzer() :
    str="//set to zero\n"
    if makestatic :
        str+="static "
    str+="void modzer{}(fp *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\ta->w[i]=0;\n"
    str+="\t}\n"
    str+="\ta->e=0;a->g=1;\n"
    str+="}\n"
    return str

def modone() :
    str="//set to one\n"
    if makestatic :
        str+="static "
    str+="void modone{}(fp *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\ta->w[0]=1;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\ta->w[i]=0;\n"
    str+="\t}\n"
    str+="\ta->e=0;a->g=1;\n"
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="}\n"
    return str

def modint() :
    str="//set to integer\n"
    if makestatic :
        str+="static "
    str+="void modint{}(int x,fp *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\ta->w[0]=(spint)x;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\ta->w[i]=0;\n"
    str+="\t}\n"
    str+="\ta->e=0;a->g=1;\n"
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="}\n"
    return str

# convert to Montgomery nresidue form
def nres(n) :
    str="//Convert m to n-residue form, n=nres(m) \n"
    if makestatic :
        str+="static "
    str+="void nres{}(const fp *m,fp *n) {{\n".format(DECOR)
    #str+="\tconst spint c->w[{}]={{".format(N)
    str+="\tconst fp c={.e=0,.g=1,.w={"
    for i in range(0,N-1) :
        str+=hex(cw[i])
        str+="u,"
    str+=hex(cw[N-1])
    str+="u}};\n"
    str+="\tmodmul{}(m,&c,n);\n".format(DECOR)
    str+="}\n"
    return str 

#convert back from Montgomery to integer form
def redc(n) :
    str="//Convert n back to normal form, m=redc(n) \n"
    if makestatic :
        str+="static "
    str+="void redc{}(const fp *n,fp *m) {{\n".format(DECOR)
    str+="\tconst fp c={.e=0,.g=1,.w={1u,"
    for i in range(1,N-1) :
        str+="0u,"
    str+="0u}};\n"
    str+="\tmodmul{}(n,&c,m);\n".format(DECOR)
    str+="\t(void)modfsb{}(m);\n".format(DECOR)
    str+="}\n"
    return str 

#conditional swap -  see Santos and Scott eprint 2025
def modcsw() :
    str="//conditional swap g and f if b=1\n"
    str+="//strongly recommend inlining be disabled using compiler specific syntax\n"
    if makestatic :
        str+="static "
    str+="void __attribute__ ((noinline)) modcsw{}(int b,volatile fp *g,volatile fp *f) {{\n".format(DECOR)
    str+="\tint i,emax,gmax;\n"
    if PSCR :
        str+="\tspint c0,c1,s,t,w,v,aux;\n"
        str+="\tstatic spint R=0;\n"
        if WL==32 :
            str+="\tR+=0x5aa5a55au;\n"
        if WL==64 :
            str+="\tR+=0x3cc3c33c5aa5a55au;\n"
        str+="\tw=R;\n"
        str+="\tc0=(~b)&(w+1);\n"
        str+="\tc1=b+w;\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\ts=g->w[i]; t=f->w[i];\n"
        str+="\t\tv=w*(t+s);\n"
        str+="\t\tf->w[i] = aux = c0*t+c1*s;\n"
        str+="\t\tf->w[i] = aux - v;\n"
        str+="\t\tg->w[i] = aux = c0*s+c1*t;\n"
        str+="\t\tg->w[i] = aux - v;\n\t}\n"
    else: 
        str+="\tspint delta,mask=-b;\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\tdelta=(g->w[i]^f->w[i])&mask;\n"
        str+="\t\tg->w[i]^=delta;\n"
        str+="\t\tf->w[i]^=delta;\n"    
        str+="\t}\n"
    str+="\temax = (g->e > f->e) ? g->e : f->e;\n"
    str+="\tgmax = (g->g > f->g) ? g->g : f->g;\n"
    str+="\tg->e=emax; f->e=emax;\n"
    str+="\tg->g=gmax; f->g=gmax;\n"
    str+="}\n"
    return str

#conditional move
def modcmv() :
    str="//conditional move g to f if b=1\n"
    str+="//strongly recommend inlining be disabled using compiler specific syntax\n"
    if makestatic :
        str+="static "
    str+="void __attribute__ ((noinline)) modcmv{}(int b,const fp *g,volatile fp *f) {{\n".format(DECOR)
    str+="\tint i,emax,gmax;\n"
    if PSCR :
        str+="\tspint c0,c1,s,t,w,aux;\n"
        str+="\tstatic spint R=0;\n"
        if WL==32 :
            str+="\tR+=0x5aa5a55au;\n"
        if WL==64 :
            str+="\tR+=0x3cc3c33c5aa5a55au;\n"
        str+="\tw=R;\n"
        str+="\tc0=(~b)&(w+1);\n"
        str+="\tc1=b+w;\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\ts=g->w[i]; t=f->w[i];\n"
        str+="\t\tf->w[i] = aux = c0*t+c1*s;\n"
        str+="\t\tf->w[i] = aux - w*(t+s);\n\t}\n"
    else :
        str+="\tspint delta,mask=-b;\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\tdelta=(g->w[i]^f->w[i])&mask;\n"        
        str+="\t\tf->w[i]^=delta;\n"    
        str+="\t}\n"
    str+="\temax = (g->e > f->e) ? g->e : f->e;\n"
    str+="\tgmax = (g->g > f->g) ? g->g : f->g;\n"
    str+="\tf->e=emax;\n" 
    str+="\tf->g=gmax;\n" 
    str+="}\n"
    return str


#shift left
def modshl(n) :
    mask=(1<<base)-1
    str="//shift left by less than a word\n"
    if makestatic :
        str+="static "
    str+="void modshl{}(unsigned int n,fp *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\ta->w[{}]=((a->w[{}]<<n)) + (a->w[{}]>>({}u-n));\n".format(N-1,N-1,N-2,base)
    str+="\tfor (i={};i>0;i--) {{\n".format(N-2)
    str+="\t\ta->w[i]=((a->w[i]<<n)&(spint)0x{:x}) + (a->w[i-1]>>({}u-n));\n\t}}\n".format(mask,base)
    str+="\ta->w[0]=(a->w[0]<<n)&(spint)0x{:x};\n".format(mask)
    str+="\ta->e+=1;\n"
    str+="}\n"
    return str 

#shift right
def modshr(n) :
    mask=(1<<base)-1
    str="//shift right by less than a word. Return shifted out part\n"
    if makestatic :
        str+="static "
    str+="int modshr{}(unsigned int n,fp *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint r=a->w[0]&(((spint)1<<n)-(spint)1);\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N-1)
    str+="\t\ta->w[i]=(a->w[i]>>n) + ((a->w[i+1]<<({}u-n))&(spint)0x{:x});\n\t}}\n".format(base,mask)
    str+="\ta->w[{}]=a->w[{}]>>n;\n".format(N-1,N-1)
    str+="\treturn r;\n}\n"
    return str

#divide by 2
def modhaf(n) :
    str="//divide by 2. Shift right 1 bit (or add p and shift right one bit)\n"
    if makestatic :
        str+="static "
    str+="void modhaf{}(fp *n) {{\n".format(DECOR)
    str+="\tint lsb;\n"    
    str+="\tfp t;\n"
    str+="\tint e=0;\n"

    str+="\t(void)prop(n);\n"
    str+="\tmodcpy{}(n,&t);\n".format(DECOR)
    str+="\tlsb=modshr{}(1,&t);\n".format(DECOR)
    str+=addp();
    str+="\t(void)prop(n);\n" 
    str+="\tmodshr{}(1,n);\n".format(DECOR)
    str+="\tmodcmv{}(1-lsb,&t,n);\n".format(DECOR)
    str+="}\n"
    return str

def mod2r() :
    str="//set a= 2^r\n"
    if makestatic :
        str+="static "
    str+="void mod2r{}(unsigned int r,fp *a) {{\n".format(DECOR)
    str+="\tunsigned int n=r/{}u;\n".format(base)
    str+="\tunsigned int m=r%{}u;\n".format(base)
    str+="\tmodzer{}(a);\n".format(DECOR)
    str+="\tif (r>={}*8) return;\n".format(Nbytes)
    str+="\ta->w[n]=1; a->w[n]<<=m;\n"
    str+="nres{}(a,a);\n}}\n".format(DECOR)
    return str

#export to byte array
def modexp() :
    str="//export to byte array\n"
    if makestatic :
        str+="static "
    str+="void modexp{}(const fp *a,char *b) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfp c;\n"
    str+="\tredc{}(a,&c);\n".format(DECOR)
    if little_endian :
        str+="\tfor (i=0;i<{};i++) {{\n".format(Nbytes)
    else :
        str+="\tfor (i={};i>=0;i--) {{\n".format(Nbytes-1)
    str+="\t\tb[i]=c.w[0]&(spint)0xff;\n"
    str+="\t\t(void)modshr{}(8,&c);\n\t}}\n".format(DECOR)
    str+="}\n"
    return str 

#import from byte array
def modimp() :
    str="//import from byte array\n"
    str+="//returns 1 if in range, else 0\n"
    if makestatic :
        str+="static "
    str+="int modimp{}(const char *b, fp *a) {{\n".format(DECOR)
    str+="\tint i,res;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\ta->w[i]=0;\n\t}\n"
    if little_endian :
        str+="\tfor (i={};i>=0;i--) {{\n".format(Nbytes-1)
    else :
        str+="\tfor (i=0;i<{};i++) {{\n".format(Nbytes)
    str+="\t\tmodshl{}(8,a);\n".format(DECOR)
    str+="\t\ta->w[0]+=(spint)(unsigned char)b[i];\n\t}\n"
    str+="\tres=modfsb(a);\n"
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="\treturn res;\n"
    str+="}\n"
    return str 

#get sign (parity of value)
def modsign() :
    str="//determine sign\n"
    if makestatic :
        str+="static "
    str+="int modsign{}(const fp *a) {{\n".format(DECOR)
    str+="\tfp c;\n"
    str+="\tredc{}(a,&c);\n".format(DECOR)
    str+="\treturn c.w[0]%2;\n"
    str+="}\n"
    return str 

#compare for equality
def modcmp() :
    str="//return true if equal\n"
    if makestatic :
        str+="static "
    str+="int modcmp{}(const fp *a,const fp *b) {{\n".format(DECOR)
    str+="\tfp c,d;\n"
    str+="\tint i,w,eq=-1;\n"
    str+="\tredc{}(a,&c);\n".format(DECOR)
    str+="\tredc{}(b,&d);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\teq&=((c.w[i]^d.w[i])-(spint)1)>>{};\n\t}}\n".format(base)
    str+="\tw=eq^(eq-1);\n"
    str+="\tw=(w+1)>>1;\n"
    str+="\treturn w;\n"
    str+="}\n"
    return str

# for timings
def time_modmul(n,ra,rb) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rap=makebig(ra,base,N)
    rbp=makebig(rb,base,N)
    str="void time_modmul{}() {{\n".format(DECOR)
    str+="\tfp x,y,z;\n"
    str+="\tint i,j;\n"
    if not embedded :
        str+="\tuint64_t start,finish;\n"
        str+="\tclock_t begin;\n"
        str+="\tint elapsed;\n"
    else :
        str+="\tlong start,finish;\n"

    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rap[i]))
    str+="\n\t"
    for i in range(0,N) :
        str+="y.w[{}]={}; ".format(i,hex(rbp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;y.e=0;y.g=1;\n"

    str+="\tnres{}(&x,&x);\n".format(DECOR)
    str+="\tnres{}(&y,&y);\n".format(DECOR)
    if embedded :
        if arduino :
            str+="\tstart=micros();\n"
        else :
            str+="\t//provide code to start counter, start=?;\n"
        str+="\tfor (j=0;j<200;j++) {\n"
        str+="\t\tmodmul{}(&x,&y,&z);\n".format(DECOR)
        str+="\t\tmodmul{}(&z,&x,&y);\n".format(DECOR)
        str+="\t\tmodmul{}(&y,&z,&x);\n".format(DECOR)
        str+="\t\tmodmul{}(&x,&y,&z);\n".format(DECOR)
        str+="\t\tmodmul{}(&z,&x,&y);\n".format(DECOR)
        str+="\t}\n"
        if arduino :
            str+="\tfinish=micros();\n"
        else :
            str+="\t//provide code to stop counter, finish=?;\n"
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if arduino :
            str+='\tSerial.print("modmul usecs= "); Serial.println((finish-start)/1000);\n'
        else :
            if cyclesorsecs :
                str+='\tprintf("modmul check %x Clock cycles= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)/1000));\n'
            else :
                str+='\tprintf("modmul check %x Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)));\n'
        str+="}\n"
    else :
        if cyclescounter :
            str+="\tstart=cpucycles();\n"
        if use_rdtsc :
            str+="\tstart=__rdtsc();\n"
        str+="\tbegin=clock();\n"
        str+="\tfor (i=0;i<{};i++)\n".format(100000//scale)
        str+="\t\tfor (j=0;j<200;j++) {\n"
        str+="\t\t\tmodmul{}(&x,&y,&z);\n".format(DECOR)
        str+="\t\t\tmodmul{}(&z,&x,&y);\n".format(DECOR)
        str+="\t\t\tmodmul{}(&y,&z,&x);\n".format(DECOR)
        str+="\t\t\tmodmul{}(&x,&y,&z);\n".format(DECOR)
        str+="\t\t\tmodmul{}(&z,&x,&y);\n".format(DECOR)
        str+="\t\t}\n"
        if cyclescounter :
            str+="\tfinish=cpucycles();\n"
        if use_rdtsc :
            str+="\tfinish=__rdtsc();\n"
        str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10*scale)
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if cyclescounter or use_rdtsc :
            str+='\tprintf("modmul check 0x%06x Clock cycles= %d Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000000//scale)
        else :
            str+='\tprintf("modmul check 0x%06x Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,elapsed);\n'
        str+="}\n"
    return str

def time_modsqr(n,r) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="void time_modsqr{}() {{\n".format(DECOR)
    str+="\tfp x,z;\n"
    str+="\tint i,j;\n"
    if not embedded :
        str+="\tuint64_t start,finish;\n"
        str+="\tclock_t begin;\n"
        str+="\tint elapsed;\n"
    else :
        str+="\tlong start,finish;\n"
    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;\n"

    str+="\tnres{}(&x,&x);\n".format(DECOR)
    if embedded :
        if arduino :
            str+="\tstart=micros();\n"
        else :
            str+="\t//provide code to start counter, start=?;\n"
        str+="\tfor (j=0;j<500;j++) {\n"
        str+="\t\tmodsqr{}(&x,&z);\n".format(DECOR)
        str+="\t\tmodsqr{}(&z,&x);\n".format(DECOR)
        str+="\t}\n"
        if arduino :
            str+="\tfinish=micros();\n"
        else :
            str+="\t//provide code to stop counter, finish=?;\n"
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if arduino :
            str+='\tSerial.print("modsqr usecs= "); Serial.println((finish-start)/1000);\n'
        else :
            if cyclesorsecs :
                str+='\tprintf("modsqr check %x Clock cycles= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)/1000));\n'
            else :
                str+='\tprintf("modsqr check %x Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)));\n'
        str+="}\n"
    else :
        if cyclescounter :
            str+="\tstart=cpucycles();\n"
        if use_rdtsc :
            str+="\tstart=__rdtsc();\n"
        str+="\tbegin=clock();\n"
        str+="\tfor (i=0;i<{};i++)\n".format(100000//scale)
        str+="\t\tfor (j=0;j<500;j++) {\n"
        str+="\t\t\tmodsqr{}(&x,&z);\n".format(DECOR)
        str+="\t\t\tmodsqr{}(&z,&x);\n".format(DECOR)
        str+="\t\t}\n"
        if cyclescounter :
            str+="\tfinish=cpucycles();\n"
        if use_rdtsc :
            str+="\tfinish=__rdtsc();\n"
        str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10*scale)
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if cyclescounter or use_rdtsc :
            str+='\tprintf("modsqr check 0x%06x Clock cycles= %d Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000000//scale)
        else :
            str+='\tprintf("modsqr check 0x%06x Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,elapsed);\n'
        str+="}\n"
    return str

def time_modinv(n,r) :
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="void time_modinv{}() {{\n".format(DECOR)
    str+="\tfp x,z;\n"
    str+="\tint i,j;\n"
    if not embedded :
        str+="\tuint64_t start,finish;\n"
        str+="\tclock_t begin;\n"
        str+="\tint elapsed;\n"
    else :
        str+="\tlong start,finish;\n"
    str+="\t"
    for i in range(0,N) :
        str+="x.w[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"
    str+="\tx.e=0;x.g=1;\n"

    str+="\tnres{}(&x,&x);\n".format(DECOR)
    if embedded :
        if arduino :
            str+="\tstart=micros();\n"
        else :
            str+="\t//provide code to start counter, start=?;\n"
        str+="\tmodinv{}(&x,NULL,&z);\n".format(DECOR)
        if arduino :
            str+="\tfinish=micros();\n"
        else :
            str+="\t//provide code to stop counter, finish=?;\n"
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if arduino :
            str+='\tSerial.print("modinv usecs= "); Serial.println((finish-start)/1000);\n'
        else :
            if cyclesorsecs :
                str+='\tprintf("modinv check %x Clock cycles= %d\\n",(int)z.w[0]&0xFFFFFF,(int)(finish-start));\n'
            else :
                str+='\tprintf("modinv check %x Microsecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)(finish-start));\n'
        str+="}\n"
    else :
        if cyclescounter :
            str+="\tstart=cpucycles();\n"
        if use_rdtsc :
            str+="\tstart=__rdtsc();\n"
        str+="\tbegin=clock();\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(50000//scale)
        str+="\t\t\tmodinv{}(&x,NULL,&z);\n".format(DECOR)
        str+="\t\t\tmodinv{}(&z,NULL,&x);\n".format(DECOR)
        str+="\t}\n"
        if cyclescounter :
            str+="\tfinish=cpucycles();\n"
        if use_rdtsc :
            str+="\tfinish=__rdtsc();\n"
        str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10000*scale)
        str+="\tredc{}(&z,&z);\n".format(DECOR)
        if cyclescounter or use_rdtsc:
            str+='\tprintf("modinv check 0x%06x Clock cycles= %d Nanosecs= %d\\n",(int)z.w[0]&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000//scale)
        else :
            str+='\tprintf("modinv check 0x%06x Microsecs= %d\\n",(int)z.w[0]&0xFFFFFF,elapsed);\n'
        str+="}\n"
    return str

def header() :
    print("\n//Automatically generated modular arithmetic C code")
    print("//Command line : python {} {} {}".format(sys.argv[0], sys.argv[1],sys.argv[2]))
    print("//Python Script by Mike Scott (Technology Innovation Institute, UAE, 2025)\n")
    print("#include <stdio.h>")
    print("#include <stdint.h>\n")
    print("#define sspint int{}_t".format(WL))
    print("#define spint uint{}_t".format(WL))
    print("#define dpint __uint{}_t".format(2*WL))
    print("#define sdpint __int{}_t".format(2*WL))

    print("#define Wordlength{} {}".format(DECOR,WL))
    print("#define Nlimbs{} {}".format(DECOR,N))
    print("#define Radix{} {}".format(DECOR,base))
    print("#define Nbits{} {}".format(DECOR,n))
    print("#define Nbytes{} {}".format(DECOR,Nbytes))
    print("#define PMOD8{} {}\n".format(DECOR,p%8))
    print("#define MONTGOMERY")
    if prime[0].isalpha() :
        print("#define",prime.upper(),"\n")
    print("typedef struct {\n\tint e;\tint g;\tspint w[Nlimbs];\n} fp;\n")
    print("#define FP_DEFINED\n")

def functions() :
    print(prop(n))
    print(modfix(n))
    print(modadd(n))
    print(modsub(n))
    print(modneg(n))
    print(modmul(n))
    print(modsqr(n))
    print(modcpy())
    print(modnsqr())
    print(modpro())
    print(modinv())
    print(nres(n))
    print(modzer())
    print(modone())

    print(modmli(n))
    print(modfsb(n))
    print(redc(n))
    print(modltn())
    print(modis1(n))
    print(modis0(n))
    print(modint())

    print(modqr())
    print(modcmv())
    print(modcsw())
    print(modsqrt())
    print(modshl(n))
    print(modshr(n))
    print(modhaf(n))
    print(mod2r())
    print(modexp())
    print(modimp())
    print(modsign())
    print(modcmp())

def main() :
    str="int main() {\n"
    str+='\tprintf("C Code generated from command line : python {} {} {}\\n");\n'.format(sys.argv[0], sys.argv[1], sys.argv[2])
    str+='\tprintf("Timing some functions - please wait\\n");\n'
    if cyclescounter :
        str+='\tprintf("%s %s\\n",cpucycles_implementation(),cpucycles_version());\n'
    str+="\ttime_modmul();\n"
    str+="\ttime_modsqr();\n"
    str+="\ttime_modinv();\n"
    str+="\treturn 0;\n"
    str+="}\n"
    return str

if len(sys.argv)!=3 :
    print("Syntax error")
    print("Valid syntax - python monty.py <word length> <prime> OR <prime name>")
    print("For example - python monty.py 64 ED500")
    print("For example - python monty.py 64 27*2**500-1")
    exit(2)

WL=int(sys.argv[1])
if WL != 32 and WL !=64 :
    print("Only 32 and 64-bit word lengths supported")
    exit(2)

prime=sys.argv[2]
p=0
base=0

# Note that number base MUST be less than wordlength WL (unsaturated).
# The radix for an n-bit prime is 2^base where base is usually 60 or 61.
# The radix must be low enough so that the sum of L 2^(2*base) double length integers does not encroach on the sign bit, 
# that is bits(L)+2*base<2*WL, where L=n/base (rounded up) is the number of limbs in the number representation. But 
# at the same time radix should be high enough to minimize L. The underused top digit allows for lazy reduction.

# More named primes can be added here

limit=2*WL
if karatsuba :
    limit=2*WL-1

if WL!=64 :
    inline=False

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

MINDEPTH=6   # recommended minimum number of consecutive modadd/subs that can impact a field element before program termination, absorption by modmul/sqr, or internally forced reset
if WL==32 :
    MINDEPTH=3
### End of user editable area

if MAXRADIX==0 :
    if WL==64 :
        MAXRADIX=62
    if WL==32 :
        MAXRADIX=30

noname=False
if p==0 :
    if not prime[0].isdigit() :
        print("This named prime not supported")
        exit(2)
    else :    
        p=eval(prime)
        noname=True    # unnamed prime

fnamec='field.c'
fnameo='field.o'

n=p.bit_length() 
if n<120 or pow(3,p-1,p)!=1 :
    print("Not a sensible modulus, too small or not a prime")
    exit(2)

print("n= ",n)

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
while N*(gmax+1)*(gmax+1)*b*b+2**WL+b*topword < 2**limit and 2*(gmax+1)*(b-1) < 2**(WL-1)  :
    gmax+=1

print("Maximum depth= ",emax);
print("Number of limbs= ",N)
print("radix= ",base)
print("excess= ",xcess)
print("Top word= ",hex(topword))
print("gmax= ",gmax)

if N>9 :
    inline=False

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
print("Compiler is "+compiler)
if karatsuba :
    print("Using Karatsuba for modmul")
else : 
    print("Using standard Comba for modmul")

# get Montgomery modulus R
R=getR(n)

# represent Montgomery constant to given radix
mc=(R*R)%p              # Montgomery constant
cw=makebig(mc,base,N)

from contextlib import redirect_stdout

makestatic=False
DECOR=""
modulus=p

import random
with open('test.c', 'w') as f:
    with redirect_stdout(f):
        header()
        functions()
f.close()

#maybe -march=rv64gc for RISC-V 
#maybe -fPIC
subprocess.call(compiler+" -march=native -mtune=native -O3 -shared -o test.so test.c", shell=True)

import ctypes
from ctypes import *
lib = ctypes.CDLL('./test.so')

wltype=c_uint64
if WL==32 :
    wltype=c_uint32

class Data(ctypes.Structure):
    _fields_=[
        ("e",ctypes.c_int),
        ("g",ctypes.c_int),
        ("w",wltype*N),
    ]

lib.modadd.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modsub.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modmul.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modsqr.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modpro.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modinv.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modsqrt.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modcpy.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.modhaf.argtypes = [ctypes.POINTER(Data)]
lib.modshl.argtypes = [c_int,ctypes.POINTER(Data)]
lib.modshr.argtypes = [c_int,ctypes.POINTER(Data)]
lib.nres.argtypes = [ctypes.POINTER(Data),ctypes.POINTER(Data)]
lib.redc.argtypes =  [ctypes.POINTER(Data),ctypes.POINTER(Data)]

print("Checking correctness.. ",end="")
print("")
xa=[]
ya=[]
ta=[] 
za=[]
for i in range(0,N) :
    xa.append(0)
    ya.append(0)
    za.append(0)
    ta.append(0)

for i in range(0,1000) :
    x=random.randint(0,2*modulus-1)
    y=random.randint(0,2*modulus-1)

    z=((x-y)*(x+y))%modulus               # typical of sequence of instructions that might arise in ECC
    rz=(z*z)%modulus
    rz=inverse(rz,p)
 
    for j in range(0,N-1) :
        xa[j]=(x%b)
        ya[j]=(y%b)
        x>>=base
        y>>=base
    xa[N-1]=x
    ya[N-1]=y

    arr_x = Data(e=1,g=1,w=(wltype * N)(*xa))
    arr_y = Data(e=1,g=1,w=(wltype * N)(*ya))
    arr_t = Data(e=1,g=1,w=(wltype * N)(*ta))
    arr_z = Data(e=1,g=1,w=(wltype * N)(*za))

    lib.nres(arr_x,arr_x)               
    lib.nres(arr_y,arr_y)

    lib.modadd(arr_x,arr_y,arr_t)
    lib.modsub(arr_x,arr_y,arr_z)
    lib.modmul(arr_t,arr_z,arr_x)
    lib.modsqr(arr_x,arr_z)
    lib.modinv(arr_z,None,arr_z)
    lib.modsqrt(arr_z,None,arr_z)   # get square root, and square it again
    lib.modsqr(arr_z,arr_z)
    lib.modhaf(arr_z)               # half it
    lib.modadd(arr_z,arr_z,arr_z)   # double it
    lib.modshl(1,arr_z);            # shift left
    lib.modshr(1,arr_z);            # shift right
      
    lib.redc(arr_z,arr_z)      
    z=0
    for j in range(N-1,-1,-1) :
        z*=b
        z+=arr_z.w[j]

    if z!=rz :
        print("Failed")
        exit(1)
print("Passed - OK")

os.remove("test.c")
os.remove("test.so")

makestatic=True
random.seed(42)
ra=random.randint(0,modulus-1)
rb=random.randint(0,modulus-1)
rs=random.randint(0,modulus-1)
ri=random.randint(0,modulus-1)

with open('time.c', 'w') as f:
    with redirect_stdout(f):
        header()
        if not embedded :
            if cyclescounter :
                print("#include <cpucycles.h>\n")
            print("#include <time.h>\n")
        if use_rdtsc :
            print("#include <x86intrin.h>\n")

        print(prop(n))
        print(modfix(n))
        print(modmul(n))
        print(nres(n))
        print(modone())
        print(modmli(n))
        print(modfsb(n))
        print(redc(n))
        print(modint())
        print(modsqr(n))
        print(modcpy())
        print(modnsqr())
        print(modpro())
        print(modinv())
        print(time_modmul(n,ra,rb))
        print(time_modsqr(n,rs))
        print(time_modinv(n,ri))
        if not embedded :
            print(main())
f.close()

#maybe -march=rv64gc for RISC-V
#maybe -fPIC
if not embedded :
    if cyclescounter :
        subprocess.call(compiler + " -march=native -mtune=native -O3 time.c -lcpucycles -o time", shell=True)
    else :
        subprocess.call(compiler + " -march=native -mtune=native -O3 time.c -o time", shell=True)
    print("For timings run ./time")
    #subprocess.call("rm time.c", shell=True)
else :
    print("Timing code is in file time.c")

# to determine code size
makestatic=False
with open(fnamec, 'w') as f:
    with redirect_stdout(f):
        header()
        functions()
f.close()

subprocess.call(compiler+" -O3 -c "+fnamec,shell=True)
subprocess.call("size "+fnameo+" > size.txt",shell=True)

f=open('size.txt')
lines=f.readlines()
info=lines[1].split()

print("Code size using -O3 = ",info[0])

subprocess.call(compiler+" -Os -c "+fnamec,shell=True)
subprocess.call("size "+fnameo+" > size.txt",shell=True)

f=open('size.txt')
lines=f.readlines()
info=lines[1].split()

print("Code size using -Os = ",info[0])
os.remove("size.txt")
os.remove(fnameo)

if decoration :
    if noname :
        print("Modulus must have a name - unable to make one for you")
        exit(1)
    DECOR="_"+prime+"_ct"

makestatic=True
with open(fnamec, 'w') as f:
    with redirect_stdout(f):
        header()
        functions()

f.close()

os.remove("ac.txt") # tidy up addchain left-overs

if formatted :
    subprocess.call("clang-format -i "+fnamec, shell=True)  # tidy up the format

if check: 
    subprocess.call("cppcheck --enable=all --addon=misc  --suppress=unusedFunction --suppress=missingIncludeSystem --suppress=checkersReport "+fnamec, shell=True)  # tidy up the format

print("field code is in field.c")

sys.exit(base)