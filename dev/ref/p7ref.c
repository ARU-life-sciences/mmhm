/* p7ref: dump HMMER 3.4's internal values, so mmhm's port can be checked bit for bit.
 *
 * Linked against the reference build (libhmmer.a + libeasel.a, impl_sse, gcc -O3); see build.sh.
 * This program only calls HMMER and prints what it computed: it does no float arithmetic of
 * its own, so what it prints is what hmmsearch uses.
 *
 *   p7ref profile MODELS.hmm         per model: profile, striped profile, bias-filter HMM,
 *                                    then length reconfiguration at several L
 *   p7ref scores  MODELS.hmm SEQS.fa per model x sequence: the filter scores hmmsearch computes
 *
 * Output is TSV. Arrays are summarised as count and wsum (sum of bits[i] * (2i+1) mod 2^64,
 * over the array in memory order); scalars are printed as raw bits in hex. Examples/p7dump.rs
 * writes the same format from mmhm.
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_hmm.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "hmmer.h"

static uint32_t fbits(float f) { uint32_t u; memcpy(&u, &f, 4); return u; }

typedef struct { uint64_t n, h; } wsum_t;
static void ws_add(wsum_t *w, uint64_t bits) { w->h += bits * (2 * w->n + 1); w->n++; }
static void ws_f(wsum_t *w, const float *v, int n) { for (int i = 0; i < n; i++) ws_add(w, fbits(v[i])); }
static void ws_u8(wsum_t *w, const uint8_t *v, int n) { for (int i = 0; i < n; i++) ws_add(w, v[i]); }
static void ws_i16(wsum_t *w, const int16_t *v, int n) { for (int i = 0; i < n; i++) ws_add(w, (uint16_t) v[i]); }
static void ws_print(const char *name, const char *sec, wsum_t w)
{ printf("%s\t%s\t%llu\t%016llx\n", name, sec, (unsigned long long) w.n, (unsigned long long) w.h); }

static void dump_profile(const P7_HMM *hmm, P7_BG *bg, P7_PROFILE *gm, P7_OPROFILE *om)
{
  const char *nm = hmm->name;
  int M = hmm->M, Kp = hmm->abc->Kp;
  int nqb = p7O_NQB(M), nqw = p7O_NQW(M), nqf = p7O_NQF(M);
  wsum_t w;
  int x, s;

  /* generic profile, as configured by hmmsearch: L=100, local multihit */
  w = (wsum_t){0, 0}; ws_f(&w, gm->tsc, M * p7P_NTRANS);              ws_print(nm, "gm.tsc", w);
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_f(&w, gm->rsc[x], (M + 1) * p7P_NR); ws_print(nm, "gm.rsc", w);
  printf("%s\tgm.xsc", nm);
  for (s = 0; s < p7P_NXSTATES * p7P_NXTRANS; s++) printf("\t%08x", fbits(gm->xsc[s / 2][s % 2]));
  printf("\t%08x\n", fbits(gm->nj));

  /* MSV / SSV bytes */
  printf("%s\tom.mf\t%08x\t%u\t%u\t%u\t%u\t%u\n", nm, fbits(om->scale_b), om->base_b, om->bias_b,
         om->tbm_b, om->tec_b, om->tjb_b);
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_u8(&w, (uint8_t *) om->rbv[x], nqb * 16); ws_print(nm, "om.rbv", w);
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_u8(&w, (uint8_t *) om->sbv[x], (nqb + p7O_EXTRA_SB) * 16); ws_print(nm, "om.sbv", w);

  /* Viterbi words */
  printf("%s\tom.vf\t%08x\t%d\t%d\t%08x", nm, fbits(om->scale_w), om->base_w, om->ddbound_w, fbits(om->ncj_roundoff));
  for (s = 0; s < p7O_NXSTATES * p7O_NXTRANS; s++) printf("\t%d", om->xw[s / 2][s % 2]);
  printf("\n");
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_i16(&w, (int16_t *) om->rwv[x], nqw * 8); ws_print(nm, "om.rwv", w);
  w = (wsum_t){0, 0}; ws_i16(&w, (int16_t *) om->twv, 8 * nqw * 8);   ws_print(nm, "om.twv", w);

  /* Forward floats */
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_f(&w, (float *) om->rfv[x], nqf * 4); ws_print(nm, "om.rfv", w);
  w = (wsum_t){0, 0}; ws_f(&w, (float *) om->tfv, 8 * nqf * 4);       ws_print(nm, "om.tfv", w);
  printf("%s\tom.xf", nm);
  for (s = 0; s < p7O_NXSTATES * p7O_NXTRANS; s++) printf("\t%08x", fbits(om->xf[s / 2][s % 2]));
  printf("\n");

  /* bias-filter HMM after SetFilter(M, compo) */
  p7_bg_SetFilter(bg, M, hmm->compo);
  printf("%s\tbg.fhmm", nm);
  for (s = 0; s < 2; s++) for (x = 0; x < 3; x++) printf("\t%08x", fbits(bg->fhmm->t[s][x]));
  printf("\t%08x\t%08x\n", fbits(bg->fhmm->pi[0]), fbits(bg->fhmm->pi[1]));
  w = (wsum_t){0, 0}; for (x = 0; x < Kp; x++) ws_f(&w, bg->fhmm->eo[x], 2); ws_print(nm, "bg.eo", w);

  /* length reconfiguration, as hmmsearch does per target sequence */
  static const int Ls[] = { 0, 1, 7, 100, 400, 1000, 33333, 100000 };
  for (int i = 0; i < (int) (sizeof(Ls) / sizeof(Ls[0])); i++) {
    int L = Ls[i];
    float nullsc;
    p7_ReconfigLength(gm, L);
    p7_oprofile_ReconfigLength(om, L);
    p7_bg_SetLength(bg, L);
    p7_bg_NullOne(bg, NULL, L, &nullsc);
    printf("%s\tlen=%d", nm, L);
    for (s = 1; s < p7P_NXSTATES; s++) printf("\t%08x\t%08x", fbits(gm->xsc[s][0]), fbits(gm->xsc[s][1]));
    for (s = 1; s < p7O_NXSTATES; s++) printf("\t%08x\t%08x", fbits(om->xf[s][0]), fbits(om->xf[s][1]));
    for (s = 1; s < p7O_NXSTATES; s++) printf("\t%d", om->xw[s][p7O_MOVE]);
    printf("\t%u\t%08x\t%08x\t%08x\t%08x\n", om->tjb_b, fbits(bg->p1), fbits(nullsc),
           fbits(bg->fhmm->t[0][0]), fbits(bg->fhmm->t[0][1]));
  }
}

static int open_models(const char *path, P7_HMMFILE **ret_hfp)
{
  char errbuf[eslERRBUFSIZE];
  if (p7_hmmfile_Open(path, NULL, ret_hfp, errbuf) != eslOK) {
    fprintf(stderr, "p7ref: can't open %s: %s\n", path, errbuf);
    return 1;
  }
  return 0;
}

int main(int argc, char **argv)
{
  if (argc < 3 || (strcmp(argv[1], "profile") && strcmp(argv[1], "scores")) ||
      (!strcmp(argv[1], "scores") && argc != 4)) {
    fprintf(stderr, "usage: p7ref profile MODELS.hmm | p7ref scores MODELS.hmm SEQS.fa\n");
    return 2;
  }
  impl_Init();
  p7_FLogsumInit();

  P7_HMMFILE *hfp = NULL;
  ESL_ALPHABET *abc = NULL;
  P7_HMM *hmm = NULL;
  int scores = !strcmp(argv[1], "scores");
  if (open_models(argv[2], &hfp)) return 1;

  ESL_SQ **seqs = NULL;
  int nseq = 0;
  int status;

  while ((status = p7_hmmfile_Read(hfp, &abc, &hmm)) == eslOK) {
    P7_BG *bg = p7_bg_Create(abc);
    P7_PROFILE *gm = p7_profile_Create(hmm->M, abc);
    P7_OPROFILE *om = p7_oprofile_Create(hmm->M, abc);
    p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);
    p7_oprofile_Convert(gm, om);

    if (!scores) {
      dump_profile(hmm, bg, gm, om);
    } else {
      if (seqs == NULL) {
        ESL_SQFILE *sqfp = NULL;
        if (esl_sqfile_OpenDigital(abc, argv[3], eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) {
          fprintf(stderr, "p7ref: can't open %s\n", argv[3]);
          return 1;
        }
        int alloc = 16;
        seqs = malloc(sizeof(ESL_SQ *) * alloc);
        seqs[0] = esl_sq_CreateDigital(abc);
        while ((status = esl_sqio_Read(sqfp, seqs[nseq])) == eslOK) {
          if (++nseq == alloc) { alloc *= 2; seqs = realloc(seqs, sizeof(ESL_SQ *) * alloc); }
          seqs[nseq] = esl_sq_CreateDigital(abc);
        }
        if (status != eslEOF) { fprintf(stderr, "p7ref: error reading %s\n", argv[3]); return 1; }
        esl_sqfile_Close(sqfp);
      }
      P7_OMX *ox = p7_omx_Create(hmm->M, 0, 0);
      p7_bg_SetFilter(bg, om->M, om->compo);
      for (int i = 0; i < nseq; i++) {
        ESL_SQ *sq = seqs[i];
        float nullsc, filtersc, ssv, msv, vit, fwd;
        int sst, mst, vst, fst;
        p7_bg_SetLength(bg, sq->n);
        p7_oprofile_ReconfigLength(om, sq->n);
        p7_bg_NullOne(bg, sq->dsq, sq->n, &nullsc);
        p7_bg_FilterScore(bg, sq->dsq, sq->n, &filtersc);
        sst = p7_SSVFilter(sq->dsq, sq->n, om, &ssv);
        mst = p7_MSVFilter(sq->dsq, sq->n, om, ox, &msv);
        p7_omx_GrowTo(ox, om->M, 0, sq->n);
        vst = p7_ViterbiFilter(sq->dsq, sq->n, om, ox, &vit);
        fst = p7_ForwardParser(sq->dsq, sq->n, om, ox, &fwd);
        printf("%s\t%s\t%" PRId64 "\t%08x\t%08x\t%d:%08x\t%d:%08x\t%d:%08x\t%d:%08x\n",
               hmm->name, sq->name, sq->n, fbits(nullsc), fbits(filtersc),
               sst, fbits(ssv), mst, fbits(msv), vst, fbits(vit), fst, fbits(fwd));
      }
      p7_omx_Destroy(ox);
    }
    p7_oprofile_Destroy(om);
    p7_profile_Destroy(gm);
    p7_bg_Destroy(bg);
    p7_hmm_Destroy(hmm);
    hmm = NULL;
  }
  if (status != eslEOF) {
    fprintf(stderr, "p7ref: error reading %s: %s\n", argv[2], hfp->errbuf);
    return 1;
  }
  for (int i = 0; i <= nseq && seqs; i++) esl_sq_Destroy(seqs[i]);
  free(seqs);
  p7_hmmfile_Close(hfp);
  esl_alphabet_Destroy(abc);
  return 0;
}
