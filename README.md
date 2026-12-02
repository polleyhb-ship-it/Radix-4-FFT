# Radix-4-FFT
True radix-4 FFT in C, around 20-25% faster than comparable radix-2 FFT.
Works for input lengths of 2^k (not just 4^k) as it includes a basecase for length N=2.

Compile with -O2 -lm (e.g. gcc -O2 Radix4FFT_withMain.c -lm").

The radix-4 method is included in "Fast Fourier Transform multiplication - a learner's log.pdf"
