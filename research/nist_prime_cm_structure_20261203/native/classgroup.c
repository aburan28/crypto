/* Exact class group Cl(D) of an imaginary quadratic order by PARI's quadclassunit
 * (Buchmann's subexponential algorithm; PARI chooses its parameters so that the result is
 * proved under GRH). Native C driver against the PARI C library, used because gp 2.15.4
 * (the only gp on the host) is too slow at |D| > 10^60; see native/classgroup.sh.
 *
 *   classgroup NAME D        one JSON line on stdout
 *   classgroup --control N   N random odd fundamental D in (-10^18, -10^6]: prints D and h
 *                            for comparison with gp's qfbclassno (a different algorithm)
 */
#include <stdio.h>
#include <string.h>
#include <pari/pari.h>

#define SEED 20261203UL

static void one(const char *name, const char *dstr)
{
  pari_sp av = avma;
  GEN D = gp_read_str(dstr), Q, cyc, prod;
  pari_timer T;
  char *digits;
  long i, ms;
  if (typ(D) != t_INT || signe(D) >= 0 || !Z_isfundamental(D))
    pari_err(e_MISC, "D must be a negative fundamental discriminant");
  setrand(utoi(SEED));
  timer_start(&T);
  Q = quadclassunit0(D, 0, NULL, DEFAULTPREC);
  ms = timer_delay(&T);
  cyc = gel(Q, 2);
  prod = gen_1;
  for (i = 1; i < lg(cyc); i++) prod = mulii(prod, gel(cyc, i));
  if (!equalii(prod, gel(Q, 1))) pari_err(e_MISC, "h != product of cyclic factors");
  digits = GENtostr(absi(D));
  pari_printf("{\"curve\":\"%s\",\"D_K\":%Ps,\"digits\":%ld,\"h\":%Ps,\"cyc\":%Ps,\"seconds\":%.1f,"
              "\"pari\":\"%s\",\"setrand\":%lu,\"conditional_on\":\"GRH\",\"driver\":\"native/classgroup.c\"}\n",
              name, D, (long)strlen(digits), gel(Q, 1), cyc, ms / 1000.0, PARIVERSION, SEED);
  pari_flush();
  set_avma(av);
}

static void control(long n)
{
  long k = 0;
  setrand(utoi(SEED));
  while (k < n) {
    pari_sp av = avma;
    GEN D = negi(addsi(1000000, randomi(powuu(10, 18))));
    if (umodiu(D, 4) == 1 && Z_isfundamental(D)) {  /* odd fundamental: D = 1 mod 4 (mod4() would reduce |D|) */
      GEN Q = quadclassunit0(D, 0, NULL, DEFAULTPREC);
      pari_printf("%Ps %Ps %Ps\n", D, gel(Q, 1), gel(Q, 2));
      k++;
    }
    set_avma(av);
  }
  pari_flush();
}

int main(int argc, char **argv)
{
  pari_init(1UL << 28, 1UL << 20);
  paristack_setsize(1UL << 28, 6UL << 30);
  if (argc == 3 && !strcmp(argv[1], "--control")) control(atol(argv[2]));
  else if (argc == 3) one(argv[1], argv[2]);
  else { fprintf(stderr, "usage: classgroup NAME D | classgroup --control N\n"); return 2; }
  pari_close();
  return 0;
}
