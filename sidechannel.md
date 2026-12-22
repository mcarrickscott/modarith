# Side channel resistance

It is important that cryptographic code does not leak information related to secrets, in particular secret keys. In the real world side-channel based attacks are much more likely to succeed than a direct attack on
the cryptography.

There are some well known techniques that massively reduce the possibility of such leakage when writing code in a high-level language.

But be aware that compilers *can* reintroduce leakage. And so can computer architectures. So always examine the assembly language output from the compiler, and if necessary change to a less leaky architecture.

# Constant time programming

There are a couple of simple rules here: Never branch on secret data. Never use secret data as an array index. So basically you need to think long and hard about every branch and every array access in your code.
One idea to to avoid *if* statements completely if possible. You will observe that there are very few in our generated code. Ideally the outcome of every *if* should be already known at compile time.

Another good idea is to completely avoid boolean (True or False) types, as a boolean almost always results in an *if* statement. By using a boolean you are telling the compiler that only two outcomes are possible,
hence encouraging it to insert a branch even if you do not use an *if*. So instead use an integer with 0 representing False and 1 representing True. And program in such a way that the compiler will infer that other 
integer values can occur. Note that a masking value (all 0s or all 1s) can easily be constructed from this integer and used subsequently to mask out certain calculations, again avoiding branching.

# Architectural leaks

Architectural leaks are much harder to prevent. A particularly insidious leak can occur from Hamming weight issues. Basically switching a logic gate from a 0 to a 1 or visa versa consumes more electricity than leaving
it in its current state. So over-writing a 0 with a 1 consumes more than overwriting a 0 with a 0. This can arise in the context of conditional moves and swaps. So by default we use an elaborate mechanism
to ameliorate this problem -- see https://eprint.iacr.org/2025/935.pdf. Interestingly we see that in Apple's recently released cryptographic library they deploy a similar technique.
