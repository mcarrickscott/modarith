
# Experimental automatic generation of finite field code for isogeny-based cryptography

In the implementation of isogeny based schemes like SQISIGN and MIKE, there is need of support for finite field arithmetic of order 
an odd prime $p$ and its quadratic extension. The prime is of the form $c.2^f-1$, a so-called Montgomery-friendly prime.

A finite field implementation suitable for standard elliptic curve cryptography would work fine in this context. However there are some differences. 
In elliptic curve cryptography modular multiplications and squaring predominate, and the contribution of modular additions and subtractions
are almost negligible. So optimizations concentrate on modular multiplications and squarings.

However this appears not to be the case for isogeny based cryptography, where modular adds/subtracts play a much more significant role.

Consider the scenario where field elements are represented as an integer whose digits are to the radix $2^b$, where $b$ is a little smaller 
than the native word length, with a *gap* of *g* bits. So a field element is an array of *n* unsigned integers. Its most significant digit
will be somewhat less than $b$, with an *excess* of *e* bits.

As an example consider the prime $3.2^{324}-1$. On a 64-bit computer field elements could be represented as $n=6$ digits (limbs) to the base $2^{60}$,
with $g=4$ and $e=34$. 

This array of *n* unsigned integers must be processed in such a way that they do not cause an overflow 
(so negative numbers are not tolerated and must not arise),

The obvious approach to modular addition in constant time is to first add the two field elements limb by limb, propagate the carries, subtract the modulus $p$,
conditionally add back $p$ if the result is negative, and propagate the carries again.

Two optimizations appear possible. 

1. Terminate after the first propagation -- which can result in a number greater than $p$.
2. Terminate after the initial addition -- which can result in limbs greater than $b$ and a number greater than $p$.

Under what circumstances can we get away with these optimizations? 

Clearly the representation can make use of the excess $e$ to permit a result greater than $p$. And it can make use of the gap $g$ to permit limbs greater than $b$.

However there is a catch. How do we know when the limits on $e$ and $g$ are exceeded, and what do we do about it? The solution is to record with each element 
its current usage of $e$ and $g$. When $g$ is all used up, we must propagate the carries. When $e$ is all used up we must do a full modular reduction, modulo $p$.

As can be seen on a 64-bit processor the gap and excess sizes are quite generous, so one or both optimizations apply most of the time, with the result that modular 
additions and subtractions are overall at least twice as fast. 

Note that the management of the gap and the excess for field elements do *not* violate constant time constraints, despite appearances. They are not based on 
the actual data, they are modified based only on worst case assumptions. In a constant time implementation they will follow the same pattern of outcomes independent 
of the data being processed. As a bonus any code banches taken will be very predictable, and hence fast.

This is a very simplified description of the approach taken here, but hopefully the reader gets the basic idea. In practice its a little different as multiple constraints
must be applied to prevent possible overflows.

# Caveat

This idea really only pays off if there is a decent *excess* (the *gap* is less important). However, depending on the prime, keeping the *excess* small may mean one less 
limb is required for the representation, which benefits modular multiplications and squarings.

Maybe the best advice is to choose the prime based only on the security level required. What may be lost by modular multiplications and squarings might be won back by
faster modular additions and subtractions.


