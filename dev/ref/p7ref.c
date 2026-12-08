/* p7ref: dump HMMER 3.4's internal values, so mmhm's port can be checked bit for bit.
 *
 * Linked against the reference build (libhmmer.a + libeasel.a, impl_sse, gcc -O3); see build.sh.
 * This program only calls HMMER and prints what it computed: it does no float arithmetic of
 * its own, so what it prints is what hmmsearch uses.
 *
 *   p7ref profile MODELS.hmm         per model: profile, striped profile, bias-filter HMM,
 *                                    then length reconfiguration at several L
 *   p7ref scores  MODELS.hmm SEQS.fa per model x sequence: the filter scores hmmsearch computes
 *   p7ref longtarget MODELS.hmm SEQS.fa  nhmmer's pipeline stage by stage (see p7ref_lt.c)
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
#include "esl_stopwatch.h"

#include "hmmer.h"

static uint32_t fbits(float f) { uint32_t u; memcpy(&u, &f, 4); return u; }

typedef struct { uint64_t n, h; } wsum_t;
static void ws_add(wsum_t *w, uint64_t bits) { w->h += bits * (2 * w->n + 1); w->n++; }
static void ws_f(wsum_t *w, const float *v, int n) { for (int i = 0; i < n; i++) ws_add(w, fbits(v[i])); }
static void ws_u8(wsum_t *w, const uint8_t *v, int n) { for (int i = 0; i < n; i++) ws_add(w, v[i]); }
static void ws_i16(wsum_t *w, const int16_t *v, int n) { for (int i = 0; i < n; i++) ws_add(w, (uint16_t) v[i]); }
/* a filter's status and score; an undecided result (eslENORESULT) leaves the score unset */
static void pr_filter(int st, float sc)
{ if (st == eslENORESULT) printf("\t%d:-", st); else printf("\t%d:%08x", st, fbits(sc)); }

/* weighted bit sum of a striped float matrix's rows i0..L (Q*3 vectors each) and special rows
 * 0..L. Backward's DP row 0 is never written in a release build (only under eslDEBUGLEVEL), so
 * it is summed from row 1. */
static uint64_t mx_sum(const P7_OMX *ox, int Q, int i0, int L)
{
  wsum_t w = {0, 0};
  for (int i = i0; i <= L; i++) ws_f(&w, (const float *) ox->dpf[i], Q * p7X_NSCELLS * 4);
  ws_f(&w, ox->xmx, (L + 1) * p7X_NXCELLS);
  return w.h;
}

static void pr_score(int st, float sc)
{ if (st == eslOK) printf("\t0:%08x", fbits(sc)); else printf("\t%d:-", st); }

/* After a Forward parser pass: the Backward parser and domain decoding, as the pipeline runs
 * them; then full Forward and Backward on the whole sequence and posterior decoding. Columns:
 * bck parser score, whether it chose its own scale factors, wsum of btot|etot|mocc, full fwd score, full bck score, and the wsums of
 * the full fwd matrix, full bck matrix and posterior matrix (as p7_Decoding leaves it). */
static void pr_posterior(P7_OPROFILE *om, ESL_SQ *sq, P7_OMX *ox, P7_OMX *oxb, P7_OMX *oxF,
                         P7_OMX *oxB, P7_DOMAINDEF *ddef)
{
  int L = sq->n, Q = p7O_NQF(om->M), st;
  float sc;
  p7_omx_GrowTo(oxb, om->M, 0, L);
  st = p7_BackwardParser(sq->dsq, L, om, ox, oxb, &sc);
  pr_score(st, sc);
  printf("\t%d", st == eslOK ? oxb->has_own_scales : -1);
  if (st == eslOK) {
    wsum_t w = {0, 0};
    p7_domaindef_GrowTo(ddef, L);
    st = p7_DomainDecoding(om, ox, oxb, ddef);
    ws_f(&w, ddef->btot, L + 1); ws_f(&w, ddef->etot, L + 1); ws_f(&w, ddef->mocc, L + 1);
    if (st == eslOK) printf("\t%016llx", (unsigned long long) w.h); else printf("\t%d:-", st);
  } else printf("\t-");

  p7_omx_GrowTo(oxF, om->M, L, L);
  p7_omx_GrowTo(oxB, om->M, L, L);
  st = p7_Forward(sq->dsq, L, om, oxF, &sc);
  pr_score(st, sc);
  if (st != eslOK) { printf("\t-\t-\t-\t-"); return; }
  st = p7_Backward(sq->dsq, L, om, oxF, oxB, &sc);
  pr_score(st, sc);
  printf("\t%016llx", (unsigned long long) mx_sum(oxF, Q, 0, L));
  if (st != eslOK) { printf("\t-\t-"); return; }
  printf("\t%016llx", (unsigned long long) mx_sum(oxB, Q, 1, L));
  st = p7_Decoding(om, oxF, oxB, oxB);
  if (st == eslOK) printf("\t%016llx", (unsigned long long) mx_sum(oxB, Q, 0, L)); else printf("\t%d:-", st);
}

/* Domain definition as the pipeline runs it after the Forward filter: Forward and Backward
 * parsers, then p7_domaindef_ByPosteriorHeuristics (fresh RNG state per region, seed 42). One
 * line per pair: counts, nexpected and a wsum of the null2 scores n2sc[0..L]; then per domain
 * env, ali and hmm coordinates, alignment length, and envsc, domcorrection, oasc as bits. */
static void pr_domains(P7_OPROFILE *om, P7_BG *bg, ESL_SQ *sq, P7_OMX *ox, P7_OMX *oxb, P7_OMX *fwd,
                       P7_OMX *bck, P7_DOMAINDEF *ddef)
{
  int L = sq->n, st;
  float sc;
  p7_bg_SetLength(bg, L);
  p7_oprofile_ReconfigLength(om, L);
  printf("%s\t%s\t%d", om->name, sq->name, L);
  p7_omx_GrowTo(ox, om->M, 0, L);
  p7_omx_GrowTo(oxb, om->M, 0, L);
  if (L == 0 || p7_ForwardParser(sq->dsq, L, om, ox, &sc) != eslOK ||
      p7_BackwardParser(sq->dsq, L, om, ox, oxb, NULL) != eslOK) { printf("\t-\n"); return; }
  st = p7_domaindef_ByPosteriorHeuristics(sq, NULL, om, ox, oxb, fwd, bck, ddef, bg, FALSE, NULL, NULL, NULL);
  wsum_t w = {0, 0};
  ws_f(&w, ddef->n2sc, L + 1);
  printf("\t%d\t%08x\t%d\t%d\t%d\t%d\t%d\t%016llx", st, fbits(ddef->nexpected), ddef->nregions,
         ddef->nclustered, ddef->noverlaps, ddef->nenvelopes, ddef->ndom, (unsigned long long) w.h);
  for (int d = 0; d < ddef->ndom; d++) {
    P7_DOMAIN *dom = &ddef->dcl[d];
    printf("\t%d-%d,%d-%d,%d-%d,%d,%08x,%08x,%08x", (int) dom->ienv, (int) dom->jenv, (int) dom->iali,
           (int) dom->jali, dom->ad->hmmfrom, dom->ad->hmmto, dom->ad->N, fbits(dom->envsc),
           fbits(dom->domcorrection), fbits(dom->oasc));
  }
  printf("\n");
  p7_domaindef_Reuse(ddef);
}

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

#include "p7ref_lt.c"

int main(int argc, char **argv)
{
  if (argc < 3 || (strcmp(argv[1], "profile") && strcmp(argv[1], "scores") && strcmp(argv[1], "bench") &&
                    strcmp(argv[1], "domains") && strcmp(argv[1], "longtarget")) ||
      (strcmp(argv[1], "profile") && argc != 4)) {
    fprintf(stderr, "usage: p7ref profile MODELS.hmm | p7ref scores|bench|domains|longtarget MODELS.hmm SEQS.fa\n");
    return 2;
  }
  impl_Init();
  p7_FLogsumInit();
  esl_exception_SetHandler(&esl_nonfatal_handler);  /* eslERANGE from Forward/Backward is a result */
  ESL_RANDOMNESS *rng = esl_randomness_CreateFast(42);

  P7_HMMFILE *hfp = NULL;
  ESL_ALPHABET *abc = NULL;
  P7_HMM *hmm = NULL;
  int scores = strcmp(argv[1], "profile") != 0;
  int bench  = !strcmp(argv[1], "bench");
  int domains = !strcmp(argv[1], "domains");
  double t_msv = 0, t_vit = 0;
  long   n_pairs = 0, n_msv_pass = 0, n_vit_pass = 0;
  if (open_models(argv[2], &hfp)) return 1;

  ESL_SQ **seqs = NULL;
  int nseq = 0;
  int status;

  while ((status = p7_hmmfile_Read(hfp, &abc, &hmm)) == eslOK) {
    if (!strcmp(argv[1], "longtarget")) {
      if (lt_model(hmm, argv[3])) return 1;
      p7_hmm_Destroy(hmm);
      hmm = NULL;
      continue;
    }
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
      P7_OMX *oxb = p7_omx_Create(hmm->M, 0, 0);
      P7_OMX *oxF = p7_omx_Create(hmm->M, 0, 0);
      P7_OMX *oxB = p7_omx_Create(hmm->M, 0, 0);
      P7_DOMAINDEF *ddef = p7_domaindef_Create(rng);
      p7_bg_SetFilter(bg, om->M, om->compo);
      if (bench) {
        /* time the filters alone, as hmmsearch calls them; a pass is score above 0 nats */
        float sc;
        ESL_STOPWATCH *w = esl_stopwatch_Create();
        esl_stopwatch_Start(w);
        for (int i = 0; i < nseq; i++) {
          p7_oprofile_ReconfigLength(om, seqs[i]->n);
          p7_MSVFilter(seqs[i]->dsq, seqs[i]->n, om, ox, &sc);
          if (sc > 0) n_msv_pass++;
        }
        esl_stopwatch_Stop(w); t_msv += w->elapsed;
        esl_stopwatch_Start(w);
        for (int i = 0; i < nseq; i++) {
          p7_oprofile_ReconfigLength(om, seqs[i]->n);
          p7_ViterbiFilter(seqs[i]->dsq, seqs[i]->n, om, ox, &sc);
          if (sc > 0) n_vit_pass++;
        }
        esl_stopwatch_Stop(w); t_vit += w->elapsed;
        esl_stopwatch_Destroy(w);
        n_pairs += nseq;
      }
      for (int i = 0; i < nseq && domains; i++) pr_domains(om, bg, seqs[i], ox, oxb, oxF, oxB, ddef);
      for (int i = 0; i < nseq && !bench && !domains; i++) {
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
        printf("%s\t%s\t%" PRId64 "\t%08x\t%08x", hmm->name, sq->name, sq->n, fbits(nullsc), fbits(filtersc));
        pr_filter(sst, ssv); pr_filter(mst, msv); pr_filter(vst, vit); pr_filter(fst, fwd);
        if (fst == eslOK && sq->n > 0) pr_posterior(om, sq, ox, oxb, oxF, oxB, ddef);
        else printf("\t-\t-\t-\t-\t-\t-\t-\t-\t-");
        printf("\n");
      }
      p7_omx_Destroy(ox); p7_omx_Destroy(oxb); p7_omx_Destroy(oxF); p7_omx_Destroy(oxB);
      p7_domaindef_Destroy(ddef);
    }
    p7_oprofile_Destroy(om);
    p7_profile_Destroy(gm);
    p7_bg_Destroy(bg);
    p7_hmm_Destroy(hmm);
    hmm = NULL;
  }
  if (bench)
    printf("hmmer\tpairs %ld\tmsv %.3f s (%ld pass)\tvit %.3f s (%ld pass)\n",
           n_pairs, t_msv, n_msv_pass, t_vit, n_vit_pass);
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
