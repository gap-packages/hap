/*****************************************************************************
  hap_resdriver: a small driver for David Green and Simon King's
  modular_resolution library (GPL v2 or later), used by HAP's
  ResolutionPrimePowerGroup(G, n : engine := "groebner").

  hap_resdriver reg <textfile> <regfile>
      Converts a text file "N d" followed by d permutations of [1..N]
      (the right-regular action of minimal generators, identity first)
      into the binary .reg file read by makeNontips.

  hap_resdriver res <RStem> <GStem> <n>
      Builds a minimal resolution of F_p over F_pG up to degree n.
      Writes the differentials to <RStem>dNN.bin and prints one line
      "degree rank" per degree.

  hap_resdriver print <matrixfile>
      Prints a MeatAxe matrix file as text: a line "nor noc field", then one
      line per row: the number k of nonzero entries followed by k pairs
      "column value" (columns from 1).

  MeatAxe's arithmetic tables are written to $MTXLIB, or else to the
  current folder.
*****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "meataxe.h"
#include "modular_resolution.h"

MTX_DEFINE_FILE_INFO

long rankProj(resol_t *resol, long n);
int ensureThisProjectiveKnown(resol_t *resol, long n);
char *differentialFile(resol_t *resol, long n);

/* next non-negative integer in the file, skipping anything else
   (GAP may break long lines with a backslash) */
static int nextLong(FILE *in, long *x)
{
  int c;
  while ((c = fgetc(in)) != EOF && (c < '0' || c > '9'));
  if (c == EOF) return 0;
  *x = 0;
  do { *x = 10 * *x + (c - '0'); } while ((c = fgetc(in)) != EOF && c >= '0' && c <= '9');
  return 1;
}

static int makeReg(const char *txt, const char *reg)
{
  FILE *in = fopen(txt, "r"), *out;
  long N, d, i, x;
  int32_t buf;
  if (!in) { fprintf(stderr, "cannot read %s\n", txt); return 1; }
  if (!nextLong(in, &N) || !nextLong(in, &d)) { fclose(in); return 1; }
  out = fopen(reg, "wb");
  if (!out) { fclose(in); return 1; }
  buf = -1; fwrite(&buf, 4, 1, out);
  buf = (int32_t) N; fwrite(&buf, 4, 1, out);
  buf = (int32_t) d; fwrite(&buf, 4, 1, out);
  for (i = 0; i < N * d; i++) {
    if (!nextLong(in, &x)) { fclose(in); fclose(out); return 1; }
    buf = (int32_t) x; fwrite(&buf, 4, 1, out);
  }
  fclose(in);
  return fclose(out) != 0;
}

static int makeResolution(char *RStem, char *GStem, long N)
{
  long n;
  resol_t *R = newResolWithGroupLoaded(RStem, GStem, N);
  if (!R) { fprintf(stderr, "could not load group %s\n", GStem); return 1; }
  for (n = 1; n <= N; n++) {
    if (n == 1) {
      /* the library builds d_1 but leaves saving it to the caller */
      Matrix_t *d1 = makeFirstDifferential(R);
      if (!d1 || MatSave(d1, differentialFile(R, 1))) return 1;
      MatFree(d1);
    }
    else if (ensureThisProjectiveKnown(R, n)) {
      fprintf(stderr, "failed in degree %ld\n", n);
      return 1;
    }
    printf("%ld %ld\n", n, rankProj(R, n));
    fflush(stdout);
  }
  freeResolutionRecord(R);
  return 0;
}

static int printMatrix(const char *fn)
{
  long i, j, k;
  Matrix_t *m = MatLoad(fn);
  if (!m) return 1;
  FfSetField(m->Field);
  FfSetNoc(m->Noc);
  printf("%d %d %d\n", m->Nor, m->Noc, m->Field);
  for (i = 0; i < m->Nor; i++) {
    PTR row = MatGetPtr(m, i);
    for (j = 0, k = 0; j < m->Noc; j++) if (FfExtract(row, j) != FF_ZERO) k++;
    printf("%ld", k);
    for (j = 0; j < m->Noc; j++) {
      FEL f = FfExtract(row, j);
      if (f != FF_ZERO) printf(" %ld %d", j + 1, FfToInt(f));
    }
    printf("\n");
  }
  MatFree(m);
  return 0;
}

int main(int argc, char **argv)
{
  MtxInitLibrary();
  {
    extern char MtxLibDir[];
    char *c = getenv("MTXLIB");
    strcpy(MtxLibDir, c ? c : ".");
  }
  if (argc == 4 && strcmp(argv[1], "reg") == 0) return makeReg(argv[2], argv[3]);
  if (argc == 5 && strcmp(argv[1], "res") == 0)
    return makeResolution(argv[2], argv[3], atol(argv[4]));
  if (argc == 3 && strcmp(argv[1], "print") == 0) return printMatrix(argv[2]);
  fprintf(stderr, "usage: hap_resdriver reg <text> <reg> | res <RStem> <GStem> <n> | print <matrix>\n");
  return 1;
}
