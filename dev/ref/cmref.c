/* cmref: dump Infernal 1.1.5's configured covariance models, so mmhm's port can be checked
 * bit for bit.
 *
 * Linked against the reference build (libinfernal.a, libhmmer.a and libeasel.a from
 * /software/team301/tRNAscan-SE/infernal-1.1.5: impl_sse, gcc -O3); see build_cm.sh. Like
 * p7ref, this program only calls Infernal and prints what it computed.
 *
 *   cmref config [-g] [--max|--nohmm] [-v] MODELS.cm
 *
 * reads each model and configures it as `cmsearch [-g] --max|--nohmm` does (configure_cm() in
 * cmsearch.c with the options cm_pipeline_Create() sets), then prints it. Scalars are printed
 * as raw bits in hex (floats) or decimal (ints); arrays per state as count and wsum (sum of
 * bits[i] * (2i+1) mod 2^64, in memory order). With -v the arrays are printed in full.
 * examples/cmdump.rs writes the same format from mmhm.
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#include "easel.h"
#include "esl_alphabet.h"

#include "hmmer.h"
#include "infernal.h"

static int verbose = 0;

static uint32_t fbits(float f) { uint32_t u; memcpy(&u, &f, 4); return u; }
static uint64_t dbits(double d) { uint64_t u; memcpy(&u, &d, 8); return u; }

typedef struct { uint64_t n, h; } wsum_t;
static void ws_add(wsum_t *w, uint64_t bits) { w->h += bits * (2 * w->n + 1); w->n++; }

static void pr_farr(const char *tag, const float *v, int n)
{
  wsum_t w = {0, 0};
  for (int i = 0; i < n; i++) ws_add(&w, fbits(v[i]));
  printf("\t%s=%d:%016llx", tag, n, (unsigned long long) w.h);
  if (verbose) { printf("["); for (int i = 0; i < n; i++) printf("%s%08x", i ? "," : "", fbits(v[i])); printf("]"); }
}

static void pr_iarr(const char *tag, const int *v, int n)
{
  wsum_t w = {0, 0};
  for (int i = 0; i < n; i++) ws_add(&w, (uint32_t) v[i]);
  printf("\t%s=%d:%016llx", tag, n, (unsigned long long) w.h);
  if (verbose) { printf("["); for (int i = 0; i < n; i++) printf("%s%d", i ? "," : "", v[i]); printf("]"); }
}

/* number of emission scores of state v: K for singlets, K*K for pairs, 0 otherwise */
static int nemit(const CM_t *cm, int v, int K)
{
  switch (cm->sttype[v]) {
  case MP_st: return K * K;
  case ML_st: case MR_st: case IL_st: case IR_st: return K;
  default: return 0;
  }
}

static void dump_config(CM_t *cm)
{
  const ESL_ALPHABET *abc = cm->abc;
  int K = abc->K, Kp = abc->Kp;

  printf("model\t%s\tM=%d\tnodes=%d\tclen=%d\tW=%d\tflags=%x\tel_selfsc=%08x\tiel_selfsc=%d\tbeta1=%016llx\tbeta2=%016llx\tnull3_omega=%08x\tpbegin=%08x\tpend=%08x\n",
         cm->name, cm->M, cm->nodes, cm->clen, cm->W, cm->flags, fbits(cm->el_selfsc), cm->iel_selfsc,
         (unsigned long long) dbits(cm->qdbinfo->beta1), (unsigned long long) dbits(cm->qdbinfo->beta2),
         fbits(cm->null3_omega), fbits(cm->pbegin), fbits(cm->pend));
  printf("null");
  for (int a = 0; a < K; a++) printf("\t%08x", fbits(cm->null[a]));
  printf("\n");
  if (cm->expA != NULL) {
    for (int m = 0; m < EXP_NMODES; m++) {
      ExpInfo_t *e = cm->expA[m];
      printf("exp\t%d\t%016llx\t%016llx\t%016llx\t%016llx\t%d\t%016llx\n", m,
             (unsigned long long) dbits(e->lambda), (unsigned long long) dbits(e->mu_extrap),
             (unsigned long long) dbits(e->mu_orig), (unsigned long long) dbits(e->dbsize),
             e->nrandhits, (unsigned long long) dbits(e->tailp));
    }
  }
  for (int nd = 0; nd < cm->nodes; nd++)
    printf("node\t%d\t%d\t%d\n", nd, cm->ndtype[nd], cm->nodemap[nd]);

  for (int v = 0; v < cm->M; v++) {
    int ne = nemit(cm, v, K);
    int no = (cm->sttype[v] == MP_st) ? Kp * Kp : (ne > 0 ? Kp : 0);
    int nt = (cm->sttype[v] == B_st) ? 0 : cm->cnum[v];
    printf("state\t%d\tst=%d\tid=%d\tnd=%d\tcfirst=%d\tcnum=%d\tplast=%d\tpnum=%d\tqdb=%d,%d,%d,%d",
           v, cm->sttype[v], cm->stid[v], cm->ndidx[v], cm->cfirst[v], cm->cnum[v], cm->plast[v], cm->pnum[v],
           cm->qdbinfo->dmin1[v], cm->qdbinfo->dmax1[v], cm->qdbinfo->dmin2[v], cm->qdbinfo->dmax2[v]);
    printf("\tbegin=%08x\tend=%08x\tbeginsc=%08x\tendsc=%08x\tibeginsc=%d\tiendsc=%d",
           fbits(cm->begin[v]), fbits(cm->end[v]), fbits(cm->beginsc[v]), fbits(cm->endsc[v]),
           cm->ibeginsc[v], cm->iendsc[v]);
    pr_farr("t", cm->t[v], nt);
    pr_farr("tsc", cm->tsc[v], (cm->sttype[v] == B_st || cm->sttype[v] == E_st) ? 0 : nt);
    pr_iarr("itsc", cm->itsc[v], (cm->sttype[v] == B_st || cm->sttype[v] == E_st) ? 0 : nt);
    pr_farr("e", cm->e[v], ne);
    pr_farr("esc", cm->esc[v], ne);
    pr_iarr("iesc", cm->iesc[v], ne);
    pr_farr("oesc", no ? cm->oesc[v] : NULL, no);
    pr_iarr("ioesc", no ? cm->ioesc[v] : NULL, no);
    pr_farr("lmesc", cm->lmesc[v], Kp);
    pr_farr("rmesc", cm->rmesc[v], Kp);
    pr_iarr("ilmesc", cm->ilmesc[v], Kp);
    pr_iarr("irmesc", cm->irmesc[v], Kp);
    printf("\n");
  }
}

/* configure_cm() in cmsearch.c, with the options cm_pipeline_Create() sets for -g, --max and
 * --nohmm. Truncated hits are off in both modes. */
static void configure(CM_t *cm, int glocal, int do_max)
{
  char errbuf[eslERRBUFSIZE];
  double fcyk_beta = 1e-7, final_beta = 1e-15;    /* --fbeta and --beta defaults */
  int check_fcyk  = do_max ? FALSE : TRUE;        /* --max: no CYK filter */
  int check_final = do_max ? FALSE : TRUE;        /* --max: final stage is non-banded */

  cm->config_opts = CM_CONFIG_SCANMX;
  if (!glocal) cm->config_opts |= CM_CONFIG_LOCAL | CM_CONFIG_HMMLOCAL | CM_CONFIG_HMMEL;
  cm->align_opts = CM_ALIGN_SMALL | CM_ALIGN_CYK | (do_max ? CM_ALIGN_NONBANDED : CM_ALIGN_QDB);
  if (CheckCMQDBInfo(cm->qdbinfo, fcyk_beta, check_fcyk, final_beta, check_final) != eslOK) {
    cm->config_opts |= CM_CONFIG_QDB;
    cm->qdbinfo->beta1 = fcyk_beta;
    cm->qdbinfo->beta2 = final_beta;
  }
  if (cm_Configure(cm, errbuf, -1) != eslOK) cm_Fail("cm_Configure: %s", errbuf);
}

int main(int argc, char **argv)
{
  int glocal = 0, do_max = 0, i = 1;
  if (argc < 3 || strcmp(argv[1], "config") != 0) {
    fprintf(stderr, "usage: cmref config [-g] [--max|--nohmm] [-v] MODELS.cm\n");
    return 1;
  }
  for (i = 2; i < argc - 1; i++) {
    if      (strcmp(argv[i], "-g") == 0)      glocal = 1;
    else if (strcmp(argv[i], "--max") == 0)   do_max = 1;
    else if (strcmp(argv[i], "--nohmm") == 0) do_max = 0;
    else if (strcmp(argv[i], "-v") == 0)      verbose = 1;
    else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
  }

  /* as cmsearch's main(): SSE flush-to-zero and the log-sum tables */
  impl_Init();
  init_ilogsum();
  FLogsumInit();
  p7_FLogsumInit();

  char errbuf[eslERRBUFSIZE];
  CM_FILE *cmfp = NULL;
  ESL_ALPHABET *abc = NULL;
  CM_t *cm = NULL;
  int status;
  if (cm_file_Open(argv[argc - 1], NULL, FALSE, &cmfp, errbuf) != eslOK) cm_Fail("open: %s", errbuf);
  while ((status = cm_file_Read(cmfp, TRUE, &abc, &cm)) == eslOK) {
    configure(cm, glocal, do_max);
    dump_config(cm);
    FreeCM(cm);
  }
  if (status != eslEOF) cm_Fail("read: %s", cmfp->errbuf);
  cm_file_Close(cmfp);
  esl_alphabet_Destroy(abc);
  return 0;
}
