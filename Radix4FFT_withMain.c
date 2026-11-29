// Radix-4 FFT, about 20% faster than corresponding Radix-2 FFT
// compile with -O2 -lm (e.g. gcc -O2 Radix4FFT_withMain.c -lm)
// Pete Olley, 2026

#include <stdint.h>
#include <complex.h>
#include <stdlib.h>
#include <stdio.h>

#define PI 3.1415926535897932384626

// example calling routine:
// sets up a saw tooth input, FFTs it, then reverses FFT to get original input.
int main()
{
  // declaration(s)
  void Radix4RecursiveFFT(double complex *OmegaFFT, double complex *x, double complex *FFT, uint64_t N, int64_t direction, uint64_t Step);

  uint64_t N = 1024 * 1024; // must be a power of 2
  printf("\n performing %ld point FFT, then reverse FFT using Radix-4 ", N);
  // allocatte memory for input and output
  double complex *input, *result;
  input = (double complex *)calloc(N, sizeof(double complex));
  result = (double complex *)calloc(N, sizeof(double complex));

  // and for sin/cos tables - note *HALF LENGTH* (N/2) for radix 4 routine
  double complex *OmegaFFT = (double complex *)malloc(N / 2 * sizeof(double complex));

  // generate sin/cos look-up tables
  double Step = 2. * PI / (double)N;
  for (uint64_t i = 0; i < N / 2; i++)
    OmegaFFT[i] = cexp(I * Step * (double)i);

  // generate an input - a saw-tooth using modulo 7
  for (uint64_t i = 0; i < N; i++)
    input[i] = i % 7;

  // print a few of the input values
  printf("\n first 10 of input are:\n");
  for (int i = 0; i < 10; i++)
    printf("%f + %fi\n", creal(input[i]), cimag(input[i]));

  // forward transform
  Radix4RecursiveFFT(OmegaFFT, input, result, N, 1, 1);

  // print a few of the FFT
  printf("\n first 6 of FFT are:\n");
  for (int i = 0; i < 6; i++)
    printf("%f + %fi\n", creal(result[i]), cimag(result[i]));

  // reverse transform NOTE: 'direction' is -1 for reverse (and the FFT in 'result' becomes the input)
  Radix4RecursiveFFT(OmegaFFT, result, input, N, -1, 1);

  // inverse FFT needs to be normalised by dividing by 'N'
  for (uint64_t i = 0; i < N; i++)
    input[i] = input[i] / ((double)N);

  printf("\n first 10 of reversed FFT are:\n");
  for (int i = 0; i < 10; i++)
    printf("%f + %fi\n", creal(input[i]), cimag(input[i]));

  // and free memory
  free(input);
  free(result);
  free(OmegaFFT);
  exit(0);
}


// Radix-4 FFT, works for any N=2^k (as it includes a basecase for N=2)
// uses adaptation of the efficient array-stepping method used in the Radix-2 FFT from Xavier Gourdon (http://xavier.gourdon.free.fr/Constants/constants.html)
void Radix4RecursiveFFT(double complex *OmegaFFT, double complex *x, double complex *FFT, uint64_t N, int64_t direction, uint64_t Step)
{
  // basecase, for N=4
  if (N == 4)
  {
    uint64_t _2xStep = Step << 1;
    uint64_t _3xStep = _2xStep + Step;
    double complex abp = x[0] + x[_2xStep];
    double complex cdp = x[Step] + x[_3xStep];
    double complex icdm = I * (x[Step] - x[_3xStep]);
    double complex abm = (x[0] - x[_2xStep]);

    // reverse tmpc for inverse transform
    if (direction < 0)
      icdm = -icdm;

    FFT[0] = abp + cdp;
    FFT[1] = icdm + abm;
    FFT[2] = abp - cdp;
    FFT[3] = abm - icdm;
    return;
  }

  // catching odd powers of 2 (ie if original Length = 2 * (4^k) ) with basecase for N=2
  if (N == 2)
  {
    FFT[0] = x[0] + x[Step];
    FFT[1] = x[0] - x[Step];
    return;
  }

  // n=1 case not needed, line kept as a reminder
  // if(N==1){ FFT[0] = x[0]; return; }

  // divide by 4
  uint64_t sub_n = N / 4;

  // Split input into 4 parts
  double complex *X_0;
  double complex *X_1;
  double complex *X_2;
  double complex *X_3;

  X_0 = x;
  X_1 = x + Step;
  X_2 = x + (Step << 1);
  X_3 = x + (Step << 1) + Step;

  // FFT for the 4 parts
  double complex *FFT_0 = FFT;
  double complex *FFT_1 = FFT + sub_n;
  double complex *FFT_2 = FFT + (sub_n << 1);
  double complex *FFT_3 = FFT + 3 * sub_n;

  Radix4RecursiveFFT(OmegaFFT, X_0, FFT_0, sub_n, direction, Step * 4);
  Radix4RecursiveFFT(OmegaFFT, X_1, FFT_1, sub_n, direction, Step * 4);
  Radix4RecursiveFFT(OmegaFFT, X_2, FFT_2, sub_n, direction, Step * 4);
  Radix4RecursiveFFT(OmegaFFT, X_3, FFT_3, sub_n, direction, Step * 4);

  // Combine FFT for the 4 parts: first get half-length of original input
  uint64_t N0by2 = (N * Step) >> 1;

  for (uint64_t k = 0; k < sub_n; k++)
  {
    uint64_t i1, i2, i3;
    double complex omega_1r, omega_2r, omega_3r;
    if (direction > 0)
    {
      //  getting 'twiddle factors' avoiding 'proper' multiplications
      //  1*k term
      i1 = k * Step;
      omega_1r = OmegaFFT[i1];
      // 2*k term, avoiding proper mults
      i2 = (i1 << 1);
      omega_2r = OmegaFFT[i2];
      // 3*k term, avoiding proper mults.
      i3 = i1 + i2;
      // i3 can exceed pi rads (N0by2 in index terms), so:
      if (i3 > N0by2)
      {
        // either move back 90 degrees (N0by2/2), and multiply by 'I' ..
        // or move back 180 degs (N0by2), and multply by i^2 = -1; 2nd option chosen as possibly faster
        i3 -= N0by2;
        omega_3r = -OmegaFFT[i3];
      }
      else
        omega_3r = OmegaFFT[i3];
    }
    else
    {
      i1 = k * Step;
      omega_1r = conj(OmegaFFT[i1]);
      i2 = (i1 << 1);
      omega_2r = conj(OmegaFFT[i2]);
      i3 = i1 + i2;
      if (i3 > N0by2)
      {
        i3 -= N0by2;
        omega_3r = -conj(OmegaFFT[i3]);
      }
      else
        omega_3r = conj(OmegaFFT[i3]);
    }

    double complex tmp_a, tmp_b, tmp_c, tmp_d;
    double complex tmp_apb, tmp_amb;
    double complex tmp_cpd, tmp_Icmd;

    tmp_a = FFT_0[k];
    tmp_b = FFT_2[k] * omega_2r;
    tmp_c = FFT_1[k] * omega_1r;
    tmp_d = FFT_3[k] * omega_3r;

    tmp_apb = tmp_a + tmp_b;
    tmp_amb = tmp_a - tmp_b;

    tmp_cpd = tmp_c + tmp_d;
    tmp_Icmd = I * (tmp_c - tmp_d);

    if (direction < 0)
      tmp_Icmd = -tmp_Icmd;

    FFT[k] = tmp_apb + tmp_cpd;
    FFT[k + sub_n] = tmp_amb + tmp_Icmd;
    FFT[k + 2 * sub_n] = -tmp_cpd + tmp_apb;
    FFT[k + 3 * sub_n] = -tmp_Icmd + tmp_amb;
  }
}