# Python program to generate reasonably efficient C/C++ modular arithmetic code for pseudo-mersenne primes using SIMD extensions
# Modulus should be a pseudo-mersenne of the form 2^n-m
# uses unsaturated radix
#
# This version generates code that uses SIMD intrinsics
# Can execute multiple operations in parallel
#
# In particular this script generates code for primes like
#
# X25519 = 2^255-19
# PM266 = 2^266-3
# NIST521 = 2^521-1
#
# requires addchain utility in the path - see https://github.com/mmcloughlin/addchain 

# Execute this program as: python3 pseudo_simd.py X25519
# Production code is output to file field.c
# 
# Mike Scott 24th November 2025
# TII
#

# Some default settings
# set SIMD engine. Default is Intel SSE
SIMD=0 # 0 for Intel SSE/AVX, 1 for ARM NEON
NLANES=2 # Number of available SIMD 64-bit lanes, 2 for SSE/NEON, 4 for AVX2, 8 for AVX512

# make sure choices are sensible..
if SIMD==0 :
    if NLANES>8 :
        NLANES=8
if SIMD==1 :
    if NLANES>2 :
        NLANES=2
if NLANES<2 :
    NLANES=2

cyclesorsecs=True     # count cycles otherwise seconds
compiler="gcc" # gcc, clang or icx (inlining can sometimes cause icx to hang)
cyclescounter=True # use Bernstein's cpucycle counter, otherwise just provide timings
use_rdtsc=False # override cpucycle and use rdtsc directly, x86 only, for better comparison with other implementations
if use_rdtsc :
    cyclescounter=False
if cyclescounter :
    use_rdtsc=False
karatsuba=False  # default setting
decoration=False # decorate function names to avoid name clashes
formatted=True # pretty up the final output
inline=True # consider encouraging inlining
scale=1 # set to 10 or 100 for faster timing loops. Default to 1
fully_propagate=False # recommended set to True for Production code
PSCR=False # Power Side Channel Resistant conditional moves and swaps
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

# Determine optimal radix
def getbase(n) :
    limbs=int(n/WL)

    while (True) :
        limbs=limbs+1
        if limbs==1 :   # must be at least 2 limbs
            limbs=2
        base=int(WL/2)
        while limbs*base<n :
            base=base+1
        if base>WL-3 :  # OK, base too large (moddadd/sub needs 3 bits), another limb required
            continue
        if limbs*(2**base-1)**2 < 2**limit :
            break
    return base


def getN(n) :
    N=int(n/base)
    if n%base!=0 :
        N=N+1
    return N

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

    str+="\tbot=MR_AND(bot,carry);\n"
    str+="\ttop=MR_AND(top,carry);\n"
    str+="\tn[0]=MR_SUB32U(n[0],bot);\n"
    str+="\tn[{}]=MR_ADD32U(n[{}],top);\n".format(N-1,N-1)

    #str+="\tn[0]-=((spint){}u)&carry;\n".format(m*x)
    #str+="\tn[{}]+=((spint)0x{:x}u)&carry;\n ".format(N-1,x*TW)
    return str

#add p
def addp() :
    str=""
    str+="\tn[0]=MR_SUB32U(n[0],bot);\n"
    str+="\tn[{}]=MR_ADD32U(n[{}],top);\n".format(N-1,N-1)    

    #str+="\tn[0]-=(spint){}u;\n".format(m*x)
    #str+="\tn[{}]+=(spint)0x{:x}u;\n".format(N-1,x*TW)
    return str

#subtract p
def subp() :
    str=""
    str+="\tn[0]=MR_ADD32U(n[0],bot);\n"
    str+="\tn[{}]=MR_SUB32U(n[{}],top);\n".format(N-1,N-1)    

    #str+="\tn[0]+=(spint){}u;\n".format(m*x)
    #str+="\tn[{}]-=(spint)0x{:x}u;\n".format(N-1,x*TW)
    return str

# Propagate carries. Modified to please MISRA requirements and clang bug
def prop(n) :
    str="//propagate carries\n"
    str+="static spint inline prop(spint *n) {\n"
    str+="\tint i;\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT((1<<{}u)-1);\n".format(base) 
    #str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)

    str+="\tsspint carry=MR_CAST32_US(n[0]);\n"
    str+="\tcarry=MR_SRA32S(carry,{}u);\n".format(base)
    #str+="\tcarry>>={}u;\n".format(base)

    str+="\tn[0]=MR_AND(n[0],mask);\n"
    #str+="\tn[0]&=mask;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N-1)

    str+="\t\tcarry=MR_ADD32S(carry,MR_CAST32_US(n[i]));\n"
    #str+="\t\tcarry+=(sspint)n[i];\n"
    str+="\t\tn[i]=MR_AND(MR_CAST32_SU(carry),mask);\n"
    #str+="\t\tn[i] = (spint)carry & mask;\n"
    str+="\t\tcarry=MR_SRA32S(carry,{}u);\n".format(base)
    #str+="\t\tcarry>>={}u;\n".format(base)
    str+="\t}\n"
    str+="\tn[{}]=MR_ADD32U(n[{}],MR_CAST32_SU(carry));\n".format(N-1,N-1)
    #str+="\tn[{}]+=(spint)carry;\n".format(N-1)
    str+="\treturn MR_CAST32_SU(MR_SRA32S(MR_CAST32_US(n[{}]),{}u));\n}}\n".format(N-1,WL-1)
    #str+="\treturn -((n[{}]>>1)>>{}u);\n}}\n".format(N-1,WL-2)
    return str

#final subtract
def modfsb(n) : 
    str="//Montgomery final subtract\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="spint inline modfsb{}(spint *n) {{\n".format(DECOR)
    else :
        str+="spint modfsb{}(spint *n) {{\n".format(DECOR)
    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m) 
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(TW) 
    str+=subp()

    str+="\tspint carry=prop(n);\n"
    str+=caddp()
    str+="\t(void)prop(n);\n"
    
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\treturn MR_AND(carry,mask);\n"
    
    #str+="\treturn (carry&1);\n"
    str+="}\n"
    return str

#modular addition
def modadd(n,m) :
    str="//Modular addition - can be used in all cases - reduce less than 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic :
        str+="void inline modadd{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)
    else :
        str+="void modadd{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)

    str+="\tspint carry;\n"
    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m*2) 
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(2*TW) 
    for i in range(0,N) :
        str+="\tn[{}]=MR_ADD32U(a[{}],b[{}]);\n".format(i,i,i)

    str+=subp()
    str+="\tcarry=prop(n);\n"
    str+=caddp()
    str+="\t(void)prop(n);\n"    
    str+="}\n"
    return str

#fast modular addition
def modaddf(n,m) :
    str="//Fast modular addition - can be used if output is consumed ONLY by multiplication or squaring\n"
    if makestatic :
        str+="static "
    if inline and makestatic :
        str+="void inline modaddf{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)
    else :
        str+="void modaddf{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)

    for i in range(0,N) :
        str+="\tn[{}]=MR_ADD32U(a[{}],b[{}]);\n".format(i,i,i)
    if not veryfastadd :
        str+="\t(void)prop(n);\n"    
    str+="}\n"
    return str

#modular subtraction
def modsub(n,m) :
    str="//Modular subtraction - can be used in all cases - reduce less than 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modsub{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)
    else :
        str+="void modsub{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)

    str+="\tspint carry;\n"
    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m*2)
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(2*TW)       

    for i in range(0,N) :
        str+="\tn[{}]=MR_SUB32U(a[{}],b[{}]);\n".format(i,i,i)

    str+="\tcarry=prop(n);\n"
    str+=caddp()

    str+="\t(void)prop(n);\n" 
    str+="}\n"
    return str

#fast modular subtraction
def modsubf(n,m) :
    str="//Fast modular subtraction - can be used if output is ONLY consumed by multiplication or squaring\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modsubf{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)
    else :
        str+="void modsubf{}(const spint *a,const spint *b,spint *n) {{\n".format(DECOR)

    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m*2)
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(2*TW)       
    str+="\tspint mpy;\n"
    for i in range(0,N) :
        str+="\tn[{}]=MR_SUB32U(a[{}],b[{}]);\n".format(i,i,i)
    if not veryfastsub :
        str+=addp()
        str+="\t(void)prop(n);\n" 
    else :
        for i in range(0,N) :
            str+="\tnmpy=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(pdg[i])
            str+="\tn[{}]=MR_ADD32U(n[{}],mpy);\n".format(i,i)
    str+="}\n"
    return str



#modular negation
def modneg(n,m) :
    str="//Modular negation\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modneg{}(const spint *b,spint *n) {{\n".format(DECOR)
    else :
        str+="void modneg{}(const spint *b,spint *n) {{\n".format(DECOR)
 
    str+="\tspint carry;\n"

    str+="\tspint zero=MR_ZERO();\n"

    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m*2)
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(2*TW)       

    for i in range(0,N) :
        str+="\tn[{}]=MR_SUB32U(zero,b[{}]);\n".format(i,i)

    str+="\tcarry=prop(n);\n"
    str+=caddp()

    str+="\t(void)prop(n);\n" 
    str+="}\n"
    return str

#multiplication macro
def getZM(str,row,n,m) :
    N=getN(n)
    xcess=N*base-n
    mm=m*2**xcess
    k=row+1
    L=N-1

    if karatsuba :
        i=row+N
        if row<N-1 :
            str+="\ttt=MR_SUB64U(d{},d{}); ".format(N-1,row)
            for m in range(N-1,int(i/2),-1) :
                str+="tt=MR_CAST64_SU(MR_MULADDS(MR_CAST64_US(tt),MR_SUB32S(MR_CAST32_US(a[{}]),MR_CAST32_US(a[{}])),MR_SUB32S(MR_CAST32_US(b[{}]),MR_CAST32_US(b[{}]))   ) );".format(m,i-m, i-m, m)
                #str+="tt+=(dpint)(sspint)((sspint)a[{}]-(sspint)a[{}])*(dpint)(sspint)((sspint)b[{}]-(sspint)b[{}]); ".format(m,i-m, i-m, m)
            if overflow :
                str+=" lo=MR_AND(MR_CAST6432(tt),mask);"
                #str+=" lo=(spint)tt & mask;"
                if row==0 :
                    str+=" t=MR_ADD64U(t,MR_ADD64U(d{},MR_MUL32_W_CONSTANT(lo,0x{:x})));".format(row,mm)
                    #str+=" t+=d{}+(dpint)lo*(dpint)0x{:x};".format(row,mm)
                else :
                    if bad_overflow :
                        str+=" t=MR_ADD64U(t,MR_ADD64U(d{},MR_MUL64_CONSTANT(MR_ADD6432U(hi,lo),0x{:x})));".format(row,mm)
                        #str+=" t+=d{}+(dpint)((hi+(dpint)lo)*0x{:x});".format(row,mm)
                    else :
                        str+=" t=MR_ADD64U(t,MR_ADD64U(d{}, MR_MUL32_W_CONSTANT(MR_ADD32U(lo,hi),0x{:x}) ));".format(row,mm)
                        #str+=" t+=d{}+(dpint)(lo+hi)*0x{:x};".format(row,mm)
                if bad_overflow :
                    str+=" hi=MR_SHR64U(tt,{}u);".format(base)
                    #str+=" hi=((dpint)tt>>{}u);".format(base)
                else :
                    str+=" hi=MR_CAST6432(MR_SHR64U(tt,{}u));".format(base)
                    #str+=" hi=(spint)((dpint)tt>>{}u);".format(base)
            else :
                str+="tt=MR_MUL64_CONSTANT(tt,0x{:x});".format(mm);
                str+=" t=MR_ADD64U(t,MR_ADD64U(d{},tt));".format(row)

                #str+="tt*=0x{:x};".format(mm)
                #str+=" t+=d{}+tt;".format(row)
        else :
            str+="\tt=MR_ADD64U(t,d{});".format(N-1)
            #str+="\tt+=d{};".format(N-1)
        i=row
        for m in range(i,int(i/2),-1) :
            str+=" t=MR_CAST64_SU(MR_MULADDS(MR_CAST64_US(t),MR_SUB32S(MR_CAST32_US(a[{}]),MR_CAST32_US(a[{}])),MR_SUB32S(MR_CAST32_US(b[{}]),MR_CAST32_US(b[{}]))  )  );".format(m,i - m, i - m, m)
            #str+=" t+=(dpint)(sspint)((sspint)a[{}]-(sspint)a[{}])*(dpint)(sspint)((sspint)b[{}]-(sspint)b[{}]); ".format(m,i - m, i - m, m) 
        if row==N-1 and overflow :
            if bad_overflow :
                str+=" t=MR_ADD64U(t,MR_MUL64_CONSTANT(hi,0x{:x}));".format(mm)
            else :
                str+=" t=MR_ADD64U(t,MR_MUL32_W_CONSTANT(hi,0x{:x}));".format(mm)

            #str+=" t+=(dpint)hi*0x{:x};".format(mm)
        str+=" spint v{}=MR_AND(MR_CAST6432(t),mask); t=MR_SHR64U(t,{}u);\n".format(row,base)
        #str+=" spint v{}=(spint)t & mask; t=(t>>{}u);\n".format(row,base)
        return str

    first=True
    while k<N :
        if EPM :
            if first :
                str+="\t"
            else :
                str+=" "
            str+="t=MR_MULADDU(t,ma{},b[{}]);".format(k,L)
        else :
            if first :
                str+="\ttt=MR_MUL32U(a[{}],b[{}]);".format(k,L)
                first=False
            else :
                str+=" tt=MR_MULADDU(tt,a[{}],b[{}]);".format(k,L)
        L-=1
        k+=1
    if row<N-1:
        if overflow :
            str+=" lo=MR_AND(MR_CAST6432(tt),mask);"
            #str+=" lo=(spint)tt & mask;"
            if row==0 :
                str+=" t=MR_MULADD32_CONSTANT(t,lo,0x{:x});".format(mm)
                #str+=" t+=(dpint)lo*(dpint)0x{:x};".format(mm)
            else :
                if bad_overflow :
                    str+=" t=MR_ADD64U(t,MR_MUL64_CONSTANT(MR_ADD6432U(hi,lo),0x{:x}));".format(mm)   
                    #str+=" t+=(hi+(dpint)lo)*(dpint)0x{:x};".format(mm)
                else :
                    str+=" t=MR_MULADD32_CONSTANT(t,MR_ADD32U(lo,hi),0x{:x});".format(mm)
                    #str+=" t+=(dpint)(spint)(lo+hi)*(dpint)0x{:x};".format(mm)
            if bad_overflow :
                str+=" hi=MR_SHR64U(tt,{}u);".format(base)
                #str+=" hi=tt>>{}u;".format(base)
            else :
                str+=" hi=MR_CAST6432(MR_SHR64U(tt,{}u));".format(base)
                #str+=" hi=(spint)(tt>>{}u);".format(base)
        else :
            if not EPM :
                str+=" tt=MR_MUL64_CONSTANT(tt,0x{:x});".format(mm)
                #str+=" tt*=0x{:x};".format(mm)
                str+=" t=MR_ADD64U(t,tt);"
                #str+=" t+=tt;"
    else :
        first=True
    
    k=0
    while k<=row :
        if first :
            str+="\tt=MR_MULADDU(t,a[{}],b[{}]);".format(k,row-k)
            #str+="\tt+=(dpint)a[{}]*(dpint)b[{}];".format(k,row-k)
            first=False
        else :
            str+=" t=MR_MULADDU(t,a[{}],b[{}]);".format(k,row-k)
            #str+=" t+=(dpint)a[{}]*(dpint)b[{}];".format(k,row-k)
        k+=1
    if row==N-1 and overflow :
        if bad_overflow :
            str+=" t=MR_ADD64U(t,MR_MUL64_CONSTANT(hi,0x{:x}));".format(mm)
        else :
            str+=" t=MR_MULADD32_CONSTANT(t,hi,0x{:x});".format(mm)
        #str+=" t+=(dpint)hi*(dpint)0x{:x};".format(mm)
    str+=" spint v{}=MR_AND(MR_CAST6432(t),mask); t=MR_SHR64U(t,{}u);\n".format(row,base)
    #str+=" spint v{}=(spint)t & mask; t=t>>{}u;\n".format(row,base)
    return str

#squaring macro
def getZS(str,row,n,m) :
    N=getN(n)
    xcess=N*base-n
    mm=m*2**xcess
    k=row+1
    L=N-1
    first=True
    dble=False
    if k<L :
        dble=True
    while k<L :
        if EPM :
            if mm!=2 :
                if dble :   
                    if first :
                        str+="\t"
                    else :
                        str+=" "   
                    str+="t=MR_MULADDU(t,ma{},ta{});".format(k,L)
                else :
                    if first :
                        str+="\tt=MR_MULADDU(t,ma{},a[{}]);".format(k,L)
                        first=False
                    else :
                        str+=" t=MR_MULADDU(t,ma{},a[{}]);".format(k,L)
            else :
                if dble :   
                    if first :
                        str+="\t"
                    else :
                        str+=" "   
                    str+="t=MR_MULADDU(t,ta{},ta{});".format(k,L)
                else :
                    if first :
                        str+="\tt=MR_MULADDU(t,ta{},a[{}]);".format(k,L)
                        first=False
                    else :
                        str+=" t=MR_MULADDU(t,ta{},a[{}]);".format(k,L)          
        else :
            if first :
                str+="\ttt=MR_MUL32U(a[{}],a[{}]);".format(k,L)
                #str+="\ttt=(dpint)a[{}]*(dpint)a[{}];".format(k,L)
                first=False
            else :
                str+=" tt=MR_MULADDU(tt,a[{}],a[{}]);".format(k,L)
                #str+=" tt+=(dpint)a[{}]*(dpint)a[{}];".format(k,L)

        L-=1
        k+=1
    if dble :
        if not EPM :
            str+=" tt=MR_ADD64U(tt,tt);"
            #str+=" tt*=2;"
    if k==L :
        if EPM :
            if first :
                str+="\t"
            else :
                str+=" " 
            if mm!=2 :   
                str+="t=MR_MULADDU(t,ma{},a[{}]);".format(k,k) 
            else :
                str+="t=MR_MULADDU(t,ta{},a[{}]);".format(k,k) 
        else :
            if first :
                str+="\ttt=MR_MUL32U(a[{}],a[{}]);".format(k,k)
                #str+="\ttt=(dpint)a[{}]*(dpint)a[{}];".format(k,k)
                first=False
            else :
                str+=" tt=MR_MULADDU(tt,a[{}],a[{}]);".format(k,k)
                #str+=" tt+=(dpint)a[{}]*(dpint)a[{}];".format(k,k)
    first=True
    if row<N-1:
        if overflow :
            str+=" lo=MR_AND(MR_CAST6432(tt),mask);"
            #str+=" lo=(spint)tt & mask;"
        else :
            if not EPM :
                str+=" tt=MR_MUL64_CONSTANT(tt,0x{:x});".format(mm)
                #str+=" tt*=0x{:x};".format(mm)
                str+=" t=MR_ADD64U(t,tt);"
                #str+=" t+=tt;"
        str+=" "
    else: 
        str+="\t"

    first=True
    k=0
    L=row
    
    dble=False
    if k<L :
        dble=True

    while k<L :
        if EPM and dble :
            str+="t=MR_MULADDU(t,a[{}],ta{});".format(k,L)
            #str+="t+=(dpint)a[{}]*(dpint)ta{};".format(k,L)
        else :
            if first :
                str+="t2=MR_MUL32U(a[{}],a[{}]);".format(k,L)
                #str+="t2=(dpint)a[{}]*(dpint)a[{}];".format(k,L)
                first=False
            else :
                str+=" t2=MR_MULADDU(t2,a[{}],a[{}]);".format(k,L)
                #str+=" t2+=(dpint)a[{}]*(dpint)a[{}];".format(k,L)
        k+=1
        L-=1

    if dble :
        if not EPM :
            str+=" t2=MR_ADD64U(t2,t2);"
            #str+=" t2*=2;"
    if k==L :
        if EPM :
            str+=" t=MR_MULADDU(t,a[{}],a[{}]);".format(k,k)
            #str+=" t+=(dpint)a[{}]*(dpint)a[{}];".format(k,k)
        else :
            if first :
                str+="t2=MR_MUL32U(a[{}],a[{}]);".format(k,k)
                #str+="t2=(dpint)a[{}]*(dpint)a[{}];".format(k,k)
                first=False
            else :
                str+=" t2=MR_MULADDU(t2,a[{}],a[{}]);".format(k,k)
                #str+=" t2+=(dpint)a[{}]*(dpint)a[{}];".format(k,k)
 

    if overflow :
        if row==N-1 : 
            if bad_overflow :
                str+=" t=MR_ADD64U(t,MR_MUL64_CONSTANT(hi,0x{:x}));".format(mm)
            else :
                str+=" t=MR_MULADD32_CONSTANT(t,hi,0x{:x});".format(mm)
            #str+=" t+=(dpint)hi*(dpint)0x{:x};".format(mm)
        else :
            if row==0 :
                str+=" t2=MR_MULADD32_CONSTANT(t2,lo,0x{:x});".format(mm)
                #str+=" t2+=(dpint)lo*(dpint)0x{:x};".format(mm)
            else :
                if bad_overflow :
                    str+=" t2=MR_ADD64U(t2,MR_MUL64_CONSTANT(MR_ADD6432U(hi,lo),0x{:x}));".format(mm)
                    #str+=" t2+=(hi+(dpint)lo)*(dpint)0x{:x};".format(mm)
                else :
                    str+=" t2=MR_MULADD32_CONSTANT(t2,MR_ADD32U(lo,hi),0x{:x});".format(mm)
                    #str+=" t2+=(dpint)(spint)(lo+hi)*(dpint)0x{:x};".format(mm)
            if bad_overflow :
                str+=" hi=MR_SHR64U(tt,{}u);".format(base)
                #str+=" hi=tt>>{}u;".format(base)
            else :
                str+=" hi=MR_CAST6432(MR_SHR64U(tt,{}u));".format(base)
                #str+=" hi=(spint)(tt>>{}u);".format(base)
    if not EPM :
        str+=" t=MR_ADD64U(t,t2);"
        #str+=" t+=t2;"
    str+=" spint v{}=MR_AND(MR_CAST6432(t),mask); t=MR_SHR64U(t,{}u);\n".format(row,base)
    #str+=" spint v{}=(spint)t & mask; t=t>>{}u;\n".format(row,base)
    return str

# second reduction pass
def second_pass(str,n,m) :
    N=getN(n)
    mask=(1<<base)-1
    xcess=N*base-n
# second reduction pass
    str+="// second reduction pass\n\n" 
    k=0
    if fred :
        str+="\tspint ut=MR_CAST6432(t);\n"  
        if xcess>0 :
            str+="\tspint smask=MR_SET_ALL_LANES_TO_CONSTANT({});\n".format((1<<(base-xcess))-1)
            str+= "\tut=MR_ADD32U(MR_SHL64U(ut,{}),MR_SHR64U(v{},{}); v{}=MR_AND(v{},smask);\n".format(xcess,N-1,base-xcess,N-1,N-1)
        if m>1 :
            str+= "\tut=MR_MUL32_CONSTANT(ut,0x{:x});\n".format(m)


        str+="\ts=MR_ADD32U(v0,MR_AND(ut,mask));\n"
        str+="\tc[0]=MR_AND(s,mask);\n"

        if carry_on :
            str+="\tut=MR_ADD32U(MR_SHR32U(s,{}),MR_SHR32U(ut,{}));\n".format(base,base)
            str+="\ts=MR_ADD32U(v1,MR_AND(ut,mask));\n"
            str+="\tc[1]=MR_AND(s,mask);\n"
            k+=1
        str+= "\tcarry=MR_ADD32U(MR_SHR32U(s,{}),MR_SHR32U(ut,{}));\n".format(base,base)

    else :
        str+="\tdpint ut=(dpint)t;\n"    
        if xcess>0 :
            str+="\tspint smask=MR_SET_ALL_LANES_TO_CONSTANT({});\n".format((1<<(base-xcess))-1)
            str+="\tut=MR_ADD6432U(MR_SHL64U(ut,{}),MR_SHR32U(v{},{})); v{}=MR_AND(v{},smask);\n".format(xcess,N-1,base-xcess,N-1,N-1)

        if m>1 :
            str+= "\tut=MR_MUL64_CONSTANT(ut,0x{:x});\n".format(m)
            #str+= "\tut*=0x{:x};\n".format(m)
        str+="\ts=MR_ADD32U(v0,MR_AND(MR_CAST6432(ut),mask));\n"   
        str+="\tc[0]=MR_AND(s,mask);\n"         

        if carry_on :
            str+="\tut=MR_ADD6432U(MR_SHR64U(ut,{}),MR_SHR32U(s,{}));\n".format(base,base)
            str+="\ts=MR_ADD32U(v1,MR_AND(MR_CAST6432(ut),mask));\n"
            str+="\tc[1]=MR_AND(s,mask);\n"
            k+=1

        str+= "\tcarry=MR_ADD32U(MR_SHR32U(s,{}),MR_CAST6432(MR_SHR64U(ut,{})));\n".format(base,base)
        #str+= "\tcarry=(s>>{})+(spint)(ut>>{});\n".format(base,base)

    k=k+1
    str+= "\tc[{}]=MR_ADD32U(v{},carry);\n".format(k,k)
    #str+= "\tc[{}]=v{}+carry;\n".format(k,k)

    for i in range(k+1,N) :
        str+= "\tc[{}]=v{};\n".format(i,i)
    if fully_propagate :
        str+="\t(void)prop(c);\n"
    str+="}\n"


    return str


# modular multiplication
# Note that allowing inlining gives significant speed-up
def modmul(n,m) :
    N=getN(n)
    mask=(1<<base)-1
    xcess=N*base-n
    mm=m*2**xcess
    str="// Modular multiplication, c=a*b mod 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modmul{}(const spint *a,const spint *b,spint *c) {{\n".format(DECOR)
    else :
        str+="void modmul{}(const spint *a,const spint *b,spint *c) {{\n".format(DECOR)
    str+="\tdpint t=MR_DZERO();\n"
    if karatsuba :
        str+="\tdpint tt;\n"
        str+="\tdpint d0=MR_MUL32U(a[0],b[0]);\n"
        #str+="\tdpint d0=(dpint)a[0]*(dpint)b[0];\n"
        for i in range(1,N) :
            str+="\tdpint d{}=MR_ADD64U(d{},MR_MUL32U(a[{}],b[{}]));\n".format(i,i-1,i,i)
            #str+="\tdpint d{}=d{}+(dpint)a[{}]*(dpint)b[{}];\n".format(i, i-1, i, i)
    else:
        if  EPM  :
            for i in range(1,N) :
                str+="\tspint ma{}=MR_MUL32_CONSTANT(a[{}],0x{:x});".format(i,i,mm)
                #str+="\tspint ma{}=a[{}]*(spint)0x{:x};\n".format(i,i,mm)
        else :
            str+="\tdpint tt;\n"

    if overflow :
        str+="\tspint lo;\n"
        if bad_overflow :
            str+="\tdpint hi;\n"   # could overflow single type
        else :
            str+="\tspint hi;\n"
    #str+="\tuspint carry,s,mask=((uspint)1<<{}u)-(uspint)1;\n".format(base)
    
    str+="\tspint carry;\n"
    str+="\tspint s;\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT((1<<{}u)-1);\n".format(base)
    #str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)

    for row in range(0,N) :
        str=getZM(str,row,n,m)

    str=second_pass(str,n,m)

    return str

# modular squaring
# Note that allowing inlining gives significant speed-up
def modsqr(n,m) :
    N=getN(n)
    mask=(1<<base)-1
    xcess=N*base-n
    mm=m*2**xcess
    str="// Modular squaring, c=a*a mod 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modsqr{}(const spint *a,spint *c) {{\n".format(DECOR)
    else :
        str+="void modsqr{}(const spint *a,spint *c) {{\n".format(DECOR)
    
    str+="\tdpint t=MR_DZERO();\n"
    #str+="\tdpint t=0;\n"

    if  EPM  :
        for i in range(1,N) :
            str+="\tspint ta{}=MR_MUL32_CONSTANT(a[{}],2);\n".format(i,i)
        if mm!=2 :
            for i in range(1,N) :
                str+="\tspint ma{}=MR_MUL32_CONSTANT(a[{}],0x{:x});\n".format(i,i,mm)
    else :
        str+="\tdpint tt;\n"
        str+="\tdpint t2;\n"
    str+="\tspint carry;\n"
    str+="\tspint s;\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT((1<<{}u)-1);\n".format(base)
    #str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)

    if overflow :
        str+="\tspint lo;\n"
        if bad_overflow :
            str+="\tdpint hi;\n"
        else :
            str+="\tspint hi;\n"

    for row in range(0,N) :
        str=getZS(str,row,n,m)

    str=second_pass(str,n,m)


    return str

# multiply by an integer
def modmli(n,m) :
    N=getN(n)
    mask=(1<<base)-1
    xcess=N*base-n
    str="// Modular multiplication by an integer, c=a*b mod 2p\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modmli{}(const spint *a,spint bw,spint *c) {{\n".format(DECOR)
    else :
        str+="void modmli{}(const spint *a,spint bw,spint *c) {{\n".format(DECOR)
    str+="\tdpint t=MR_DZERO();\n"
    #str+="\tdpint t=0;\n"

    str+="\tspint carry;\n"
    str+="\tspint s;\n"
    #str+="\tspint bw=_mm_set2_epi32(b);\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT((1<<{}u)-1);\n".format(base)
    #str+="\tspint mask=((spint)1<<{}u)-(spint)1;\n".format(base)

    for i in range(0,N) :
        str+="\tt=MR_MULADDU(t,a[{}],bw); ".format(i)
        str+="spint v{}=MR_AND(MR_CAST6432(t),mask); t=MR_SHR64U(t,{}u);\n".format(i,base)
        #str+="\tt+=(dpint)a[{}]*(dpint)b; ".format(i)
        #str+="spint v{}=(spint)t & mask; t=t>>{}u;\n".format(i,base)

    str=second_pass(str,n,m)

    return str

def modcpy() :
    str="//copy\n"
    if makestatic :
        str+="static "
    if inline and makestatic:
        str+="void inline modcpy{}(const spint *a,spint *c) {{\n".format(DECOR)
    else :
        str+="void modcpy{}(const spint *a,spint *c) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tc[i]=a[i];\n"
    str+="\t}\n"
    str+="}\n"
    return str

def modnsqr() :
    str="//square n times\n"
    if makestatic :
        str+="static "
    str+="void modnsqr{}(spint *a,int n) {{\n".format(DECOR)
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
    str="//Calculate progenitor - use optimal addition chain\n"
    if makestatic :
        str+="static "
    str+="void modpro{}(const spint *w,spint *z) {{\n".format(DECOR)
    str+="\tspint x[{}];\n".format(N)

    for i in range(0,ntmps) :
        str+="\tspint t{}[{}];\n".format(i,N)

    str+="\tmodcpy{}(w,x);\n".format(DECOR)
    for i in range(1,len(lines)) :
        info=lines[i].split()
        if info[0]=="double" :
            str+="\tmodsqr{}({},{});\n".format(DECOR,info[2],info[1])
        if info[0]=="add" :
            str+="\tmodmul{}({},{},{});\n".format(DECOR,info[2],info[3],info[1])
        if info[0]=="shift" :
            if info[1]!=info[2] :
                str+="\tmodcpy{}({},{});\n".format(DECOR,info[2],info[1])
            str+="\tmodnsqr{}({},{});\n".format(DECOR,info[1],int(info[3]))
    str+="}\n"
    f.close()
    return str

#modular inversion
def modinv() :
    str="//calculate inverse, provide progenitor h if available, NULL if not\n"
    if makestatic :
        str+="static "
    str+="void modinv{}(const spint *x,const spint *h,spint *z) {{\n".format(DECOR)
    if PM1D2>1 :
        str+="\tint i;\n"
    str+="\tspint s[{}];\n".format(N)
    str+="\tspint t[{}];\n".format(N)
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,t);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodcpy{}(h,t);\n".format(DECOR)
    str+="\t}\n"
    str+="\tmodcpy{}(x,s);\n".format(DECOR)
    if PM1D2>1 :
        str+="\tfor (i=0;i<{};i++) {{\n".format(PM1D2-1)
        str+="\t\tmodsqr{}(s,s);\n".format(DECOR)
        str+="\t\tmodmul{}(s,x,s);\n".format(DECOR)
        str+="\t}\n"

    str+="\tmodnsqr{}(t,{});\n".format(DECOR,PM1D2+1)
    str+="\tmodmul{}(s,t,z);\n".format(DECOR)
    str+="}\n"
    return str

#test for quadratic residue
def modqr() :
    str="//Test for quadratic residue, provide progenitor h if available, NULL if not\n"
    if makestatic :
        str+="static "
    str+="spint modqr{}(const spint *h,const spint *x) {{\n".format(DECOR)
    str+="\tspint r[{}];\n".format(N)
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,r);\n".format(DECOR)
    str+="\t\tmodsqr{}(r,r);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodsqr{}(h,r);\n".format(DECOR)
    str+="\t}\n" 
    str+="\tmodmul{}(r,x,r);\n".format(DECOR)
    if PM1D2>1 :
        str+="\tmodnsqr{}(r,{});\n".format(DECOR,PM1D2-1)
    str+="\treturn modis1{}(r) | modis0{}(x);\n}}\n".format(DECOR,DECOR)
    return str

#modular square root
def modsqrt() :
    str="//Modular square root, provide progenitor h if available, NULL if not\n"
    if makestatic :
        str+="static "
    str+="void modsqrt{}(const spint *x,const spint *h,spint *r) {{\n".format(DECOR)
    if PM1D2>1 :
        str+="\tint k;\n"
        str+="\tspint t[{}];\n".format(N)
        str+="\tspint b[{}];\n".format(N)
        str+="\tspint v[{}];\n".format(N)
        str+="\tspint z[{}]={{".format(N)
        for i in range(0,N-1) :
            str+=hex(ROI[i])
            str+=","
        str+=hex(ROI[N-1])
        str+="};\n"
    str+="\tspint s[{}];\n".format(N)
    str+="\tspint y[{}];\n".format(N)
    str+="\tif (h==NULL) {\n"
    str+="\t\tmodpro{}(x,y);\n".format(DECOR)
    str+="\t} else {\n"
    str+="\t\tmodcpy{}(h,y);\n".format(DECOR)
    str+="\t}\n" 
    str+="\tmodmul{}(y,x,s);\n".format(DECOR)
    if PM1D2>1 :
        str+="\tmodmul{}(s,y,t);\n".format(DECOR)
        str+="\tnres{}(z,z);\n".format(DECOR)
        str+="\tfor (k={};k>1;k--) {{\n".format(PM1D2)
        str+="\t\tmodcpy{}(t,b);\n".format(DECOR)

        str+="\t\tmodnsqr{}(b,k-2);\n".format(DECOR)

        str+="\t\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n";
        str+="\t\tspint d=MR_SUB32U(one,modis1{}(b));\n".format(DECOR)


        #str+="\t\tint d=1-modis1{}(b);\n".format(DECOR)
        str+="\t\tmodmul{}(s,z,v);\n".format(DECOR)
        str+="\t\tmodcmv{}(d,v,s);\n".format(DECOR)
        str+="\t\tmodsqr{}(z,z);\n".format(DECOR)
        str+="\t\tmodmul{}(t,z,v);\n".format(DECOR)
        str+="\t\tmodcmv{}(d,v,t);\n".format(DECOR)
        str+="\t}\n" 
    str+="\tmodcpy{}(s,r);\n".format(DECOR)
    str+="}\n"
    return str

# test for unity
def modis1(n) :
    str="//is unity?\n"
    if makestatic :
        str+="static "
    str+="spint modis1{}(const spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint c[{}];\n".format(N)
    str+="\tspint c0;\n"
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tspint d=MR_ZERO();\n"
    #str+="\tspint d=0;\n"
    str+="\tredc{}(a,c);\n".format(DECOR)
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\td=MR_OR(d,c[i]);\n\t}\n"
    #str+="\t\td|=c[i];\n\t}\n"
    #str+="\tc0=(spint)c[0];\n"
    str+="\treturn MR_AND(MR_AND(one,MR_SHR32U(MR_SUB32U(d,one),{}u)),MR_SHR32U(MR_SUB32U(MR_XOR(c[0],one),one),{}u));\n}}\n".format(base,base)
    #str+="\treturn ((spint)1 & ((d-(spint)1)>>{}u) & (((c0^(spint)1)-(spint)1)>>{}u));\n}}\n".format(base,base)
    return str

#test for zero
def modis0(n) :
    str="//is zero?\n"
    if makestatic :
        str+="static "
    str+="spint modis0{}(const spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint c[{}];\n".format(N)
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tspint d=MR_ZERO();\n"
    #str+="\tspint d=0;\n"
    str+="\tredc{}(a,c);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\td=MR_OR(d,c[i]);\n\t}\n" 
    #str+="\t\td|=c[i];\n\t}\n"
    str+="\treturn MR_AND(MR_SHR32U(MR_SUB32U(d,one),{}u),one);\n}}\n".format(base)
    #str+="\treturn ((spint)1 & ((d-(spint)1)>>{}u));\n}}\n".format(base)
    return str

#test for lexically less than
def modltn() :
    str="//is lexically less than?\n"
    if makestatic :
        str+="static "
    str+="spint modltn{}(const spint *a,const spint *b) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint c[{}],d[{}];\n".format(N,N)
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tredc{}(a,c);\n".format(DECOR)
    str+="\tredc{}(b,d);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tc[i]=MR_SUB32U(c[i],d[i]);\n\t}\n"
    str+="\treturn MR_AND(prop(c),one);\n"
    str+="}\n"
    return str

#set to zero
def modzer() :
    str="//set to zero\n"
    if makestatic :
        str+="static "
    str+="void modzer{}(spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\ta[i]=MR_ZERO();\n"
    #str+="\t\ta[i]=0;\n"
    str+="\t}\n"
    str+="}\n"
    return str

#set to unity
def modone() :
    str="//set to one\n"
    if makestatic :
        str+="static "
    str+="void modone{}(spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\t\ta[0]=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    #str+="\ta[0]=1;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\ta[i]=MR_ZERO();\n"
    #str+="\t\ta[i]=0;\n"
    str+="\t}\n"
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="}\n"
    return str

#set to a small integer
def modint() :
    str="//set to integer\n"
    if makestatic :
        str+="static "
    str+="void modint{}(int x,spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\ta[0]=MR_SET_ALL_LANES_TO_CONSTANT(x);\n"  
    #str+="\ta[0]=(spint)x;\n"
    str+="\tfor (i=1;i<{};i++) {{\n".format(N)
    str+="\t\ta[i]=MR_ZERO();\n"
    #str+="\t\ta[i]=0;\n"
    str+="\t}\n"
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="}\n"
    return str

# convert to internal form
def nres(n) :
    str="//Convert m to internal form, n=nres(m) \n"
    if makestatic :
        str+="static "
    str+="void nres{}(const spint *m,spint *n) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tn[i]=m[i];\n"
    str+="\t}\n"
    str+="}\n"
    return str 

#convert back to integer form (and do final subtract)
def redc(n) :
    str="//Convert n back to normal form, m=redc(n) \n"
    if makestatic :
        str+="static "
    str+="void redc{}(const spint *n,spint *m) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\tm[i]=n[i];\n"
    str+="\t}\n"
    str+="\t(void)modfsb{}(m);\n".format(DECOR)
    str+="}\n"
    return str 

#conditional swap -  see Santos and Scott eprint 2025
def modcsw() :
    str="//conditional swap g and f if d=1\n"
    str+="//strongly recommend inlining be disabled using compiler specific syntax\n"
    if makestatic :
        str+="static "
    str+="void __attribute__ ((noinline)) modcsw{}(spint b,volatile spint *g,volatile spint *f) {{\n".format(DECOR)
    str+="\tint i;\n"
    if PSCR :
        str+="\tspint c0,c1,s,t,w,v,aux;\n"

        str+="\tstatic uint32_t R[2]={0,0};\n"
        str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
        str+="\tR[0]+=0x5aa5a55au;\n"
        str+="\tR[1]+=0x7447e88eu;\n"    

        str+="\tw=MR_SET_EACH_LANE_TO_CONSTANT(R);\n"

        str+="\tc0=MR_ANDNOT(b,MR_ADD32U(w,one));\n"
        str+="\tc1=MR_ADD32U(b,w);\n" 

        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\ts=g[i]; t=f[i];\n"
        str+="\t\tv=MR_MUL32U(w,MR_ADD32U(t,s));\n"
        #str+="\t\tv=w*(t+s);\n"
        str+="\t\tf[i]=aux=MR_ADD32U(MR_MUL32U(c0,t),MR_MUL32U(c1,s));\n"    
        str+="\t\tf[i]=MR_SUB32U(aux,v);\n"
        #str+="\t\tf[i] = aux = c0*t+c1*s;\n"
        #str+="\t\tf[i] = aux - v;\n"
        str+="\t\tg[i]=aux=MR_ADD32U(MR_MUL32U(c0,s),MR_MUL32U(c1,t));\n"    
        str+="\t\tg[i]=MR_SUB32U(aux,v);\n\t}\n"
        #str+="\t\tg[i] = aux = c0*s+c1*t;\n"
        #str+="\t\tg[i] = aux - v;\n\t}\n"
        str+="}\n"
    else :
        str+="\tspint zero=MR_ZERO();\n"
        str+="\tspint delta,mask=MR_SUB32U(zero,b);\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\tdelta=MR_AND(MR_XOR(g[i],f[i]),mask);\n"
        str+="\t\tg[i]=MR_XOR(g[i],delta);\n"
        str+="\t\tf[i]=MR_XOR(f[i],delta);\n\t}\n"
        str+="}\n"
    return str

#conditional move
def modcmv() :
    str="//conditional move g to f if d=1\n"
    str+="//strongly recommend inlining be disabled using compiler specific syntax\n"
    if makestatic :
        str+="static "
    str+="void __attribute__ ((noinline)) modcmv{}(spint b,const spint *g,volatile spint *f) {{\n".format(DECOR)
    str+="\tint i;\n"
    if PSCR :
        str+="\tspint c0,c1,s,t,w,aux;\n"
        str+="\tstatic uint32_t R[2]={0,0};\n"
        str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
        str+="\tR[0]+=0x5aa5a55au;\n"
        str+="\tR[1]+=0x7447e88eu;\n"  

        str+="\tw=MR_SET_EACH_LANE_TO_CONSTANT(R);\n"
        #str+="\tw=R;\n"

        str+="\tc0=MR_ANDNOT(b,MR_ADD32U(w,one));\n"
        str+="\tc1=MR_ADD32U(b,w);\n" 
        #str+="\tc0=(~b)&(w+1);\n"
        #str+="\tc1=b+w;\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\ts=g[i]; t=f[i];\n"
        str+="\t\tf[i]=aux=MR_ADD32U(MR_MUL32U(c0,t),MR_MUL32U(c1,s));\n"    
        str+="\t\tf[i]=MR_SUB32U(aux,MR_ADD32U(t,s));\n\t}\n"
        #str+="\t\tf[i] = aux = c0*t+c1*s;\n"
        #str+="\t\tf[i] = aux - w*(t+s);\n\t}\n"
        str+="}\n"
    else :
        str+="\tspint zero=MR_ZERO();\n"
        str+="\tspint delta,mask=MR_SUB32U(zero,b);\n"
        str+="\tfor (i=0;i<{};i++) {{\n".format(N)
        str+="\t\tdelta=MR_AND(MR_XOR(g[i],f[i]),mask);\n"
        str+="\t\tf[i]=MR_XOR(f[i],delta);\n\t}\n"
        str+="}\n"
    return str


#shift left
def modshl(n) :
    N=getN(n)
    mask=(1<<base)-1
    str="//shift left by less than a word\n"
    if makestatic :
        str+="static "
    str+="void modshl{}(unsigned int n,spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x});\n".format(mask)
    str+="\ta[{}]=MR_ADD32U(MR_SHL32U(a[{}],n),MR_SHR32U(a[{}],{}u-n));\n".format(N-1,N-1,N-2,base)
    #str+="\ta[{}]=((a[{}]<<n)) | (a[{}]>>({}u-n));\n".format(N-1,N-1,N-2,base)
    str+="\tfor (i={};i>0;i--) {{\n".format(N-2)
    str+="\t\ta[i]=MR_ADD32U(MR_AND(MR_SHL32U(a[i],n),mask),MR_SHR32U(a[i-1],{}u-n));\n\t}}\n".format(base)
    #str+="\t\ta[i]=((a[i]<<n)&(spint)0x{:x}) | (a[i-1]>>({}u-n));\n\t}}\n".format(mask,base)
    str+="\ta[0]=MR_AND(MR_SHL32U(a[0],n),mask);\n"
    #str+="\ta[0]=(a[0]<<n)&(spint)0x{:x};\n".format(mask)
    str+="}\n"
    return str 

#shift right
def modshr(n) :
    N=getN(n)
    mask=(1<<base)-1
    str="//shift right by less than a word. Return shifted out part\n"
    if makestatic :
        str+="static "
    str+="spint modshr{}(unsigned int n,spint *a) {{\n".format(DECOR)
    str+="\tint i;\n"
    str+="\tspint mask=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x});\n".format(mask)
    str+="\tspint mskn=MR_SET_ALL_LANES_TO_CONSTANT((1<<n)-1);\n"    
    str+="\tspint r=MR_AND(a[0],mskn);\n"
    #str+="\tspint r=a[0]&(((spint)1<<n)-(spint)1);\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N-1)
    str+="\t\ta[i]=MR_ADD32U(MR_SHR32U(a[i],n),MR_AND(MR_SHL32U(a[i+1],{}u-n),mask));\n\t}}\n".format(base)
    #str+="\t\ta[i]=(a[i]>>n) | ((a[i+1]<<({}u-n))&(spint)0x{:x});\n\t}}\n".format(base,mask)
    str+="\ta[{}]=MR_SHR32U(a[{}],n);\n".format(N-1,N-1)
    #str+="\ta[{}]=a[{}]>>n;\n".format(N-1,N-1)
    str+="\treturn r;\n}\n"
    return str

#divide by 2
def modhaf(n) :
    N=getN(n)
    str="//divide by 2. Shift right 1 bit (or add p and shift right one bit)\n"
    if makestatic :
        str+="static "
    str+="void modhaf{}(spint *n) {{\n".format(DECOR)
    str+="\tspint lsb,one,d;\n"    
    str+="\tspint t[{}];\n".format(N)
    str+="\tspint bot=MR_SET_ALL_LANES_TO_CONSTANT({}u);\n".format(m) 
    str+="\tspint top=MR_SET_ALL_LANES_TO_CONSTANT(0x{:x}u);\n".format(TW)  
    str+="\t(void)prop(n);\n"
    str+="\tmodcpy{}(n,t);\n".format(DECOR)
    str+="\tlsb=modshr{}(1,t);\n".format(DECOR)
    str+=addp();
    str+="\t(void)prop(n);\n" 
    str+="\tmodshr{}(1,n);\n".format(DECOR)
    str+="\tone=MR_SET_ALL_LANES_TO_CONSTANT(1);\n";
    str+="\td=MR_SUB32U(one,lsb);\n".format(DECOR)
    str+="\tmodcmv{}(d,t,n);\n".format(DECOR)
    str+="}\n"
    return str

def mod2r() :
    str="//set a= 2^r\n"
    if makestatic :
        str+="static "
    str+="void mod2r{}(unsigned int r,spint *a) {{\n".format(DECOR)
    str+="\tunsigned int n=r/{}u;\n".format(base)
    str+="\tunsigned int m=r%{}u;\n".format(base)
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tmodzer{}(a);\n".format(DECOR)
    str+="\tif (r>={}*8) return;\n".format(Nbytes)
    str+="\ta[n]=one; a[n]=MR_SHL32U(a[n],m);\n}\n"
    #str+="\ta[n]=1; a[n]<<=m;\n}\n"
    return str

#export to byte array
def modexp() :
    str="//export to byte array\n"
    if makestatic :
        str+="static "
    str+="void modexp{}(const spint *a,char *b[]) {{\n".format(DECOR)
    str+="\tint i,j;\n"
    str+="\tchar *ptr;\n"
    str+="\tspint c[{}];\n".format(N)
    str+="\tredc{}(a,c);\n".format(DECOR)
    if little_endian :
        str+="\tfor (i=0;i<{};i++) {{\n".format(Nbytes)
    else :
        str+="\tfor (i={};i>=0;i--) {{\n".format(Nbytes-1)

    for j in range(0,NLANES) :
        str+="\t\tptr=b[{}];\n".format(j)
        str+="\t\tif (ptr!=NULL) ptr[i]=MR_EXTRACT(c[0],{});\n".format(j)
    str+="\t\t(void)modshr{}(8,c);\n\t}}\n".format(DECOR)
    str+="}\n"
    return str 

#import from byte array
def modimp() :
    str="//import from byte array\n"
    str+="//returns 1 if in range, else 0\n"
    if makestatic :
        str+="static "
    str+="spint modimp{}(const char *b[], spint *a) {{\n".format(DECOR)
    str+="\tint i,j;\n"
    str+="\tspint res;\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\ta[i]=MR_ZERO();\n\t}\n"
    #str+="\t\ta[i]=0;\n\t}\n"
    if little_endian :
        str+="\tfor (i={};i>=0;i--) {{\n".format(Nbytes-1)
    else :
        str+="\tfor (i=0;i<{};i++) {{\n".format(Nbytes)
    str+="\t\tmodshl{}(8,a);\n".format(DECOR)
    str+="\t\tuint32_t bc[8];\n"
    str+="\t\tfor (j=0;j<{};j++) {{\n".format(NLANES)
    str+="\t\t\tconst char *ptr=b[j];\n"
    str+="\t\t\tif (ptr!=NULL) bc[j]=(unsigned char)ptr[i];\n"
    str+="\t\t\telse bc[j]=0;\n"
    str+="\t\t}\n"
    str+="\t\ta[0]=MR_ADD32U(a[0],MR_SET_EACH_LANE_TO_CONSTANT(bc));\n"
    str+="\t}\n"
    
    str+="\tres=modfsb{}(a);\n".format(DECOR)
    str+="\tnres{}(a,a);\n".format(DECOR)
    str+="\treturn res;\n"
    str+="}\n"
    return str 

#get sign (parity of value)
def modsign() :
    str="//determine sign\n"
    if makestatic :
        str+="static "
    str+="spint modsign{}(const spint *a) {{\n".format(DECOR)
    str+="\tspint c[{}];\n".format(N)
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tredc{}(a,c);\n".format(DECOR)
    str+="\treturn MR_AND(c[0],one);\n"
    #str+="\treturn c[0]%2;\n"
    str+="}\n"
    return str

#compare for equality
def modcmp() :
    str="//return true if equal\n"
    if makestatic :
        str+="static "
    str+="spint modcmp{}(const spint *a,const spint *b) {{\n".format(DECOR)
    str+="\tspint c[{}],d[{}];\n".format(N,N)
    str+="\tint i;\n"
    str+="\tspint one=MR_SET_ALL_LANES_TO_CONSTANT(1);\n"
    str+="\tspint eq=one;\n"
    str+="\tredc{}(a,c);\n".format(DECOR)
    str+="\tredc{}(b,d);\n".format(DECOR)
    str+="\tfor (i=0;i<{};i++) {{\n".format(N)
    str+="\t\teq=MR_AND(eq,MR_AND(MR_SHL32U(MR_SUB32U(MR_XOR(c[i],d[i]),one),{}),one));\n\t}}\n".format(base)
    #str+="\t\teq&=(((c[i]^d[i])-1)>>{})&1;\n\t}}\n".format(base)
    str+="\treturn eq;\n"
    str+="}\n"
    return str

# for timings
def time_modmul(n,ra,rb) :
    N=getN(n)
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rap=makebig(ra,base,N)
    rbp=makebig(rb,base,N)

    str="void time_modmul{}() {{\n".format(DECOR)
    str+="\tspint x[{}],y[{}],z[{}];\n".format(N,N,N)
    str+="\tint i,j;\n"

    str+="\tuint64_t start,finish;\n"
    str+="\tclock_t begin;\n"
    str+="\tint elapsed;\n"

    str+="\t"
    for i in range(0,N) :
        str+="x[{}]=MR_SET_ALL_LANES_TO_CONSTANT({}); ".format(i,hex(rap[i]))
        #str+="x[{}]={}; ".format(i,hex(rap[i]))
    str+="\n\t"
    for i in range(0,N) :
        str+="y[{}]=MR_SET_ALL_LANES_TO_CONSTANT({}); ".format(i,hex(rbp[i]))
        #str+="y[{}]={}; ".format(i,hex(rbp[i]))
    str+="\n"

    str+="\tnres{}(x,x);\n".format(DECOR)
    str+="\tnres{}(y,y);\n".format(DECOR)

    if cyclescounter :
        str+="\tstart=cpucycles();\n"
    if use_rdtsc :
        str+="\tstart=__rdtsc();\n"
    str+="\tbegin=clock();\n"
    str+="\tfor (i=0;i<{};i++)\n".format(100000//scale)
    str+="\t\tfor (j=0;j<200;j++) {\n"
    str+="\t\t\tmodmul{}(x,y,z);\n".format(DECOR)
    str+="\t\t\tmodmul{}(z,x,y);\n".format(DECOR)
    str+="\t\t\tmodmul{}(y,z,x);\n".format(DECOR)
    str+="\t\t\tmodmul{}(x,y,z);\n".format(DECOR)
    str+="\t\t\tmodmul{}(z,x,y);\n".format(DECOR)
    str+="\t\t}\n"
    if cyclescounter :
        str+="\tfinish=cpucycles();\n"
    if use_rdtsc :
        str+="\tfinish=__rdtsc();\n"
    str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10*scale)
    str+="\tredc{}(z,z);\n".format(DECOR)
    if cyclescounter or use_rdtsc :
        str+='\tprintf("modmul check 0x%06x Clock cycles= %d Nanosecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000000//scale)
    else :
        str+='\tprintf("modmul check 0x%06x Nanosecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,elapsed);\n'
    str+="}\n"
    return str

def time_modsqr(n,r) :
    N=getN(n)
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="void time_modsqr{}() {{\n".format(DECOR)
    str+="\tspint x[{}],z[{}];\n".format(N,N)
    str+="\tint i,j;\n"

    str+="\tuint64_t start,finish;\n"
    str+="\tclock_t begin;\n"
    str+="\tint elapsed;\n"

    str+="\t"
    for i in range(0,N) :
        str+="x[{}]=MR_SET_ALL_LANES_TO_CONSTANT({}); ".format(i,hex(rp[i]))
        #str+="x[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"

    str+="\tnres{}(x,x);\n".format(DECOR)

    if cyclescounter :
        str+="\tstart=cpucycles();\n"
    if use_rdtsc :
        str+="\tstart=__rdtsc();\n"
    str+="\tbegin=clock();\n"
    str+="\tfor (i=0;i<{};i++)\n".format(100000//scale)
    str+="\t\tfor (j=0;j<500;j++) {\n"
    str+="\t\t\tmodsqr{}(x,z);\n".format(DECOR)
    str+="\t\t\tmodsqr{}(z,x);\n".format(DECOR)
    str+="\t\t}\n"
    if cyclescounter :
        str+="\tfinish=cpucycles();\n"
    if use_rdtsc :
        str+="\tfinish=__rdtsc();\n"
    str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10*scale)
    str+="\tredc{}(z,z);\n".format(DECOR)
    if cyclescounter or use_rdtsc :
        str+='\tprintf("modsqr check 0x%06x Clock cycles= %d Nanosecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000000//scale)
    else :
        str+='\tprintf("modsqr check 0x%06x Nanosecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,elapsed);\n'
    str+="}\n"
    return str

def time_modinv(n,r) :
    N=getN(n)
    mask=(1<<base)-1
    bit=n%base
    smask=(1<<bit)-1
    rp=makebig(r,base,N)
    str="void time_modinv{}() {{\n".format(DECOR)
    str+="\tspint x[{}],z[{}];\n".format(N,N)
    str+="\tint i,j;\n"

    str+="\tuint64_t start,finish;\n"
    str+="\tclock_t begin;\n"
    str+="\tint elapsed;\n"

    str+="\t"
    for i in range(0,N) :
        str+="x[{}]=MR_SET_ALL_LANES_TO_CONSTANT({}); ".format(i,hex(rp[i]))
        #str+="x[{}]={}; ".format(i,hex(rp[i]))
    str+="\n"

    str+="\tnres{}(x,x);\n".format(DECOR)

    if cyclescounter :
        str+="\tstart=cpucycles();\n"
    if use_rdtsc :
        str+="\tstart=__rdtsc();\n"
    str+="\tbegin=clock();\n"
    str+="\tfor (i=0;i<{};i++) {{\n".format(50000//scale)
    str+="\t\t\tmodinv{}(x,NULL,z);\n".format(DECOR)
    str+="\t\t\tmodinv{}(z,NULL,x);\n".format(DECOR)
    str+="\t}\n"
    if cyclescounter :
        str+="\tfinish=cpucycles();\n"
    if use_rdtsc :
        str+="\tfinish=__rdtsc();\n"
    str+="\telapsed = {}*(clock() - begin) / CLOCKS_PER_SEC;\n".format(10000*scale)
    str+="\tredc{}(z,z);\n".format(DECOR)
    if cyclescounter or use_rdtsc:
        str+='\tprintf("modinv check 0x%06x Clock cycles= %d Nanosecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,(int)((finish-start)/{}ULL),elapsed);\n'.format(100000//scale)
    else :
        str+='\tprintf("modinv check 0x%06x Microsecs= %d\\n",MR_EXTRACT(z[0],0)&0xFFFFFF,elapsed);\n'
    str+="}\n"
    return str

def header() :
    print("\n//Automatically generated modular arithmetic C code for pseudo-Mersenne primes")
    print("//Command line : python {} {}".format(sys.argv[0], sys.argv[1]))
    print("//Python Script by Mike Scott (Technology Innovation Institute, UAE, 2025)\n")
    print("#include <stdio.h>")
    print("#include <stdint.h>")
    print("#define SSE4 0")
    print("#define AVX2 1")
    print("#define AVX512 2")
    print("#define NEON 3")
    if SIMD==0 : # Intel
        print("#include <emmintrin.h>")
        print("#include <smmintrin.h>\n")

        if NLANES==2 :
            print("#define sspint __m128i")
            print("#define spint __m128i")
            print("#define dpint __m128i")
            print("#define SIMD_ENGINE SSE4")
            print("#define SIMD_LANES 2\n")
        if NLANES==4 :
            print("#include <immintrin.h>\n")
            print("#define sspint __m256i")
            print("#define spint __m256i")
            print("#define dpint __m256i")
            print("#define SIMD_ENGINE AVX2")
            print("#define SIMD_LANES 4\n")
        if NLANES==8 :
            print("#include <immintrin.h>\n")
            print("#define sspint __m512i")
            print("#define spint __m512i")
            print("#define dpint __m512i")
            print("#define SIMD_ENGINE AVX512")
            print("#define SIMD_LANES 8\n")
    if SIMD==1 : # ARM
        print("#include <arm_neon.h>")
        if NLANES==2 :
            print("#define sspint int32x2_t")
            print("#define spint uint32x2_t")
            print("#define dpint uint64x2_t")
            print("#define sdpint int64x2_t")
            print("#define SIMD_ENGINE NEON")
            print("#define SIMD_LANES 2\n")
    print('#include "simd.h"')
    print("#define Wordlength{} {}".format(DECOR,WL))
    print("#define Nlimbs{} {}".format(DECOR,N))
    print("#define Radix{} {}".format(DECOR,base))
    print("#define Nbits{} {}".format(DECOR,n))
    print("#define Nbytes{} {}".format(DECOR,Nbytes))
    print("#define PMOD8{} {}\n".format(DECOR,p%8))
    print("#define MERSENNE")
    if prime[0].isalpha() :
        print("#define",prime,"\n")

def functions() :
    #print(intrinsics())
    print(prop(n))
    print(modfsb(n))
    print(modadd(n,m))
    print(modaddf(n,m))
    print(modsub(n,m))
    print(modsubf(n,m))
    print(modneg(n,m))
    print(modmli(n,m))
    print(modmul(n,m))
    print(modsqr(n,m))
    print(modcpy())
    print(modnsqr())
    print(modpro())
    print(modinv())
    print(nres(n))
    print(redc(n))
    print(modis1(n))
    print(modis0(n))
    print(modltn())
    print(modzer())
    print(modone())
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
    str+='\tprintf("C Code generated from command line : python {} {}\\n");\n'.format(sys.argv[0], sys.argv[1])
    str+='\tprintf("Timing some functions - please wait\\n");\n'
    if cyclescounter :
        str+='\tprintf("%s %s\\n",cpucycles_implementation(),cpucycles_version());\n'
    str+="\ttime_modmul();\n"
    str+="\ttime_modsqr();\n"
    str+="\ttime_modinv();\n"
    str+="\treturn 0;\n"
    str+="}\n"
    return str

if len(sys.argv)!=2 :
    print("Syntax error")
    print("Valid syntax - python pseudo_sse.py <prime> OR <prime name>")
    print("For example - python pseudo_sse.py X25519")
    print("For example - python pseudo_sse.py 2**255-19")
    exit(2)

WL=32

prime=sys.argv[1]

n=0
base=0
m=0
limit=2*WL
if karatsuba :
    limit=2*WL-1
# Note that number base MUST be less than wordlength WL (unsaturated).
# The radix for an n-bit prime is 2^base where base is usually in the range 51-60 for a 64-bit processor, 26-30 for 
# 32-bit and 12-13 for 16 bit
# The radix must be low enough so that the sum of L 2^(2*base) double length integers does not encroach on the sign bit, 
# that is bits(L)+2*base<2*WL, where L=n/base (rounded up) is the number of limbs in the number representation. But 
# at the same time radix should be high enough to minimize L. An underused top digit allows for lazy reduction.


### Start of user editable area

inline=False

# More named primes can be added here
p=0

if prime=="PM266" :
    p=2**266-3

if prime=="NUMS256W" :
    p=2**256-189

if prime=="NUMS256E" :
    p=2**256-189

if prime=="NIST521" :
    p=2**521-1
    base=29

if prime=="ED521" :
    p=2**521-1

if prime=="ED25519" :
    p=2**255-19

if prime=="X25519" :
    p=2**255-19
    
if prime=="C2065" :
    p=2**206-5

if prime=="PM336" :
    p=2**336-3

if prime=="PM383" :
    p=2**383-187

if prime=="C41417" :
    p=2**414-17

if prime=="PM512" :
    p=2**512-569


### End of user editable area

noname=False
if p==0 :
    if prime[0].isdigit() :
        p=eval(prime)
        noname=True    # unnamed prime
    else :
        print("This named modulus not supported (not a pseudo-Mersenne?)")
        exit(2)

n=p.bit_length() 
if n<120 or pow(3,p-1,p)!=1 :
    print("Not a sensible modulus, too small or not a prime")
    exit(2)
#if n>360 and WL==16 :
#    print("Modulus probably too big for 16-bit processor")
#    exit(1)

if base==0 :
    base=getbase(n)   # use default radix
m=2**n-p
b=2**base

# find biggest power of 2 which divides p-1
p1=p-1                           
PM1D2=0
while (p1%2)==0 :
    PM1D2+=1
    p1>>=1
e=(1<<PM1D2)
PE=(p-1-e)//(2*e)                # exponent for use in inversion, QR check, and for square roots
cline="addchain search {} > inv.acc".format(PE)
subprocess.call(cline, shell=True)
if remove_unused() :
    print("Problem in addchain - unused variables need to be removed")
subprocess.call("addchain gen inv.acc > ac.txt", shell=True)
os.remove("inv.acc")

if m>=b :
    print("Not an exploitable pseudo-Mersenne - Use Montgomery method instead")
    exit(1)

# get number of limbs
N=getN(n)
xcess=N*base-n
mm=m*2**xcess

if N>9 :
    inline=False

# check for excess too large
if mm >= 2**(WL-1) : #or m*((N+2)*2**(2*WL)) >= 2**(2*base+WL-1-xcess) :
    print("Unfortunate choice of radix - excess",xcess,"too large - try using smaller radix")
    exit(1)

if (n%base)==0 :
    TW=b
else :
    TW=(1<<(n%base)) # Top word of prime

#get number of bytes for export
Nbytes=n//8
if (n%8)!=0 :
    Nbytes+=1

#get a non-trivial root of unity
qnr=0
roi=0
if PM1D2==1: 
    roi=p-1
if PM1D2==2:
    roi=pow(2,(p-1)//4,p)
if PM1D2>2 : 
    qnr=2
    while pow(qnr,(p-1)//2,p)==1 :
        qnr+=1
    roi=pow(qnr,(p-1)//e,p)

# convert to radix representation
ROI=makebig(roi,base,N)

mod8=p%8
print("Prime is of length",n,"bits and =",mod8,"mod 8. Chosen radix is",base,"bits, using",N,"limbs with excess of",xcess,"bits")
print("Compiler is "+compiler) 
if karatsuba :
    print("Using Karatsuba for modmul")
else : 
    print("Using standard Comba for modmul")

# faster reduction
fred=False
if (N+1)*(b-1)*mm < 2**WL :
    fred=True
    print("Tighter reduction")

overflow=False
bad_overflow=False
if b*b*mm*N >= 2**(limit) :
    overflow=True
    print("Possibility of overflow... using alternate method")
    if b*b*(N-1) >= 2**(limit-3) :
        bad_overflow=True
        print("Overflow requires extra resource")

# check if multiplication can be done single precision
EPM=False
if not overflow :
    if b*mm<2**WL : 
        EPM=True
        print("Fully Exploitable Pseudo-Mersenne detected")

veryfastadd=False
veryfastsub=False

if overflow :
    if 4*b*b*(N+1) < 2**limit :
        veryfastadd=True
    if 9*b*b*(N+1) < 2**limit :
        veryfastsub=True
else:
    if 4*b*b*mm*N < 2**limit :
        veryfastadd=True
    if 9*b*b*mm*N < 2**limit :
        veryfastsub=True    

# dont sacrifice these feature for fast add/subs
if EPM:
    if 2*b*mm >= 2**WL :
        veryfastadd=False
    if 3*b*mm >= 2**WL :
        veryfastsub=False

if overflow and not bad_overflow :
    if 4*b*b*(N-1) >= 2**(limit-3) :
        veryfastadd=False
    if 9*b*b*(N-1) >= 2**(limit-3) :
        veryfastsub=False

if veryfastadd :
    print("Very fast modular addition possible")
if veryfastsub :
    print("Very fast modular subtraction possible")

if veryfastsub:
# process prime limbs so that 2*limb>radix
    pdg=makebig(p,base,N)
    for i in range(0,N) :
        pdg[i]*=2       # limbs of 2p      

# Do we need to propagate carries a bit further?
carry_on=False
if m*(2**(2*WL-base+xcess)+2**(base-xcess)) >= 2**(2*base) :
    print("Must propagate carries one limb further in second pass ")
    carry_on=True

# generate WL bit modular multiplication and squaring code for Mersenne prime 2^n-m
# where the unsaturated radix is 2^base and base<WL 

from contextlib import redirect_stdout

# Note that the accumulated partial products must not exceed the double precision limit. 
# If NOT using karatsuba this limit can be 2**(2*WL), otherwise 2**(2*WL-1)
# If NOT using karatsuba use unsigned integer types to store limbs, otherwise use signed types

DECOR=""
modulus=p
import random

makestatic=True
random.seed(42)
ra=random.randint(0,modulus-1)
rb=random.randint(0,modulus-1)
rs=random.randint(0,modulus-1)
ri=random.randint(0,modulus-1)

with open('time.c', 'w') as f:
    with redirect_stdout(f):
        header()
        
        if cyclescounter :
            print("#include <cpucycles.h>\n")
        print("#include <time.h>\n")
        if use_rdtsc :
            print("#include <x86intrin.h>\n")
        #print(intrinsics())
        print(prop(n))
        print(modfsb(n))
        print(modmul(n,m))
        print(modsqr(n,m))
        print(modcpy())
        print(modnsqr())
        print(modpro())
        print(modinv())
        print(nres(n))
        print(redc(n))
        print(time_modmul(n,ra,rb))
        print(time_modsqr(n,rs))
        print(time_modinv(n,ri))
        print(main())

f.close()

#maybe -march=rv64gc for RISC-V
#maybe -fPIC
   # Create timing program for this processor
if cyclescounter :
    subprocess.call(compiler + " -march=native -mtune=native -O3 time.c -lcpucycles -o time", shell=True)
else :
    subprocess.call(compiler + " -march=native -mtune=native -O3 time.c -o time", shell=True)
print("For timings run ./time")
    #subprocess.call("rm time.c", shell=True)



# to determine code size
makestatic=False
with open('field.c', 'w') as f:
    with redirect_stdout(f):
        header()
        functions()
f.close()

subprocess.call(compiler+" -march=native -O3 -c field.c",shell=True)
subprocess.call("size field.o > size.txt",shell=True)

f=open('size.txt')
lines=f.readlines()
info=lines[1].split()

print("Code size using -O3 = ",info[0])

subprocess.call(compiler+" -march=native -Os -c field.c",shell=True)
subprocess.call("size field.o > size.txt",shell=True)

f=open('size.txt')
lines=f.readlines()
info=lines[1].split()

print("Code size using -Os = ",info[0])
#subprocess.call("rm size.txt",shell=True)     
#subprocess.call("rm field.o",shell=True)  
os.remove("size.txt")
os.remove("field.o")

if decoration :
    if noname :
        DECOR="_"+str(n)+str(m)+"_ct"
    else :
        DECOR="_"+prime+"_ct"

makestatic=True
with open('field.c', 'w') as f:
    with redirect_stdout(f):
        header()
        functions()
f.close()

os.remove("ac.txt")

if formatted :
    subprocess.call("clang-format -i field.c", shell=True)  # tidy up the format

print("Field code is in field.c")

sys.exit(base)
