/* cmref_hb: dump Infernal 1.1.5's CP9 HMMs, HMM bands, HMM banded scans and HMM banded
 * alignments, so mmhm's port (src/cm/cp9.rs, hmmband.rs, scan_hb.rs, align_hb.rs) can be
 * checked bit for bit. Linked as cmref.c is (build_cm_hb.sh); it only calls Infernal and prints
 * what it computed. examples/cmdump_hb.rs writes the same format from mmhm.
 *
 *   cmref_hb sizes
 *   cmref_hb cp9   [-g] [--pass P] MODELS.cm (with --pass also Lcp9, Rcp9, Tcp9 and the
 *                  truncation penalties)
 *   cmref_hb bands [-g] [--tau X] [--win N] [--pass P] MODELS.cm SEQS.fa
 *   cmref_hb scan  [-g] [--tau X] [--win N] [--pass P] [--inside] [--null3] [-T BITS] MODELS.cm SEQS.fa
 *   cmref_hb align [-g] [--tau X] [--win N] [--pass P] [-T BITS] [--amx MB] MODELS.cm SEQS.fa
 *
 * --pass P (2-5) runs pipeline pass P (PLI_PASS_*) instead of the standard pass 1: the model
 * is configured for truncated hits (CM_CONFIG_TRUNC, as cmsearch without --notrunc), bands
 * come from the pass's CP9 (cp9_IterateSeq2Bands() with pass P), the scans are TrCYKScanHB()
 * and FTrInsideScanHB() and alignments cm_TrAlignHB() with the hit's mode, after
 * cp9_ShiftCMBands(..., TRUE). Bands then also print the truncation fields (thresholds,
 * sp/ep, marginal bands and the J/L/R/T valid flags), hits and alignments their mode.
 *
 * Models are configured as the default cmsearch pipeline configures them (local unless -g, no
 * truncated hits). Each sequence and its reverse complement is cut into envelopes (the whole
 * strand, or windows of N residues every N/2 with --win), and each envelope is processed as
 * pli_dispatch_cm_search() does with HMM bands (standard pass): cp9_IterateSeq2Bands() at
 * tau (default 5e-6), maxtau 0.05 and the matrix size limit from W, then (scan) FastCYKScanHB()
 * or FastFInsideScanHB(), or (align) FastFInsideScanHB() and every hit aligned as
 * pli_align_hit() does: bands shifted to the hit, cm_AlignHB() with optimal accuracy and
 * posteriors, or HB CYK at twice the size limit if that is too big. Floats are printed as bits.
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "hmmer.h"
#include "infernal.h"

static float g_amx = 0.; /* --amx: alignment size limit, instead of the one from W */
static int g_pass = PLI_PASS_STD_ANY; /* --pass */
static uint32_t fbits(float f) { uint32_t u; memcpy(&u, &f, 4); return u; }
static unsigned long long dbits(double d) { uint64_t u; memcpy(&u, &d, 8); return (unsigned long long) u; }

typedef struct { uint64_t n, h; } wsum_t;
static void ws_add(wsum_t *w, uint64_t bits) { w->h += bits * (2 * w->n + 1); w->n++; }

static void configure(CM_t *cm, int glocal)
{
  char errbuf[eslERRBUFSIZE];
  double fcyk_beta = 1e-7, final_beta = 1e-15;
  cm->config_opts = CM_CONFIG_SCANMX;
  if (g_pass != PLI_PASS_STD_ANY) cm->config_opts |= CM_CONFIG_TRUNC;
  if (!glocal) cm->config_opts |= CM_CONFIG_LOCAL | CM_CONFIG_HMMLOCAL | CM_CONFIG_HMMEL;
  cm->align_opts = CM_ALIGN_HBANDED | CM_ALIGN_POST | CM_ALIGN_OPTACC;
  cm->search_opts = 0;
  if (CheckCMQDBInfo(cm->qdbinfo, fcyk_beta, TRUE, final_beta, TRUE) != eslOK) {
    cm->config_opts |= CM_CONFIG_QDB;
    cm->qdbinfo->beta1 = fcyk_beta;
    cm->qdbinfo->beta2 = final_beta;
  }
  if (cm_Configure(cm, errbuf, -1) != eslOK) cm_Fail("cm_Configure: %s", errbuf);
}

static void dump_cp9(CM_t *cm, CP9_t *h)
{
  int K = cm->abc->K, Kp = cm->abc->Kp, k, x, c;
  printf("cp9\t%s\tM=%d\tflags=%x\tel_self=%08x\tel_selfsc=%d\tnull=%08x,%08x,%08x,%08x\n", cm->name, h->M,
         h->flags & (CPLAN9_LOCAL_BEGIN | CPLAN9_LOCAL_END | CPLAN9_EL), fbits(h->el_self), h->el_selfsc,
         fbits(h->null[0]), fbits(h->null[1]), fbits(h->null[2]), fbits(h->null[3]));
  for (k = 0; k <= h->M; k++) {
    printf("k\t%d\tt=", k);
    for (x = 0; x < cp9_NTRANS; x++) printf("%s%08x", x ? "," : "", fbits(h->t[k][x]));
    printf("\tmat=");
    for (x = 0; x < K; x++) printf("%s%08x", x ? "," : "", k ? fbits(h->mat[k][x]) : 0u);
    printf("\tins=");
    for (x = 0; x < K; x++) printf("%s%08x", x ? "," : "", fbits(h->ins[k][x]));
    printf("\tbegin=%08x\tend=%08x", k ? fbits(h->begin[k]) : 0u, k ? fbits(h->end[k]) : 0u);
    printf("\thas_el=%d\tel_from=", h->has_el[k]);
    for (c = 0; c < h->el_from_ct[k]; c++) printf("%s%d", c ? "," : "", h->el_from_idx[k][c]);
    printf("\tmsc=");
    for (x = 0; x < Kp; x++) printf("%s%d", x ? "," : "", k ? h->msc[x][k] : 0);
    printf("\tisc=");
    for (x = 0; x < Kp; x++) printf("%s%d", x ? "," : "", h->isc[x][k]);
    printf("\totsc=");
    for (x = 0; x < cp9O_NTRANS; x++) printf("%s%d", x ? "," : "", h->otsc[k * cp9O_NTRANS + x]);
    printf("\tmap=");
    for (x = 0; x < 3; x++) printf("%s%d,%d", x ? ";" : "", cm->cp9map->hns2cs[k][x][0], cm->cp9map->hns2cs[k][x][1]);
    printf("\n");
  }
  printf("k\t%d\tel_from=", h->M + 1);
  for (c = 0; c < h->el_from_ct[h->M + 1]; c++) printf("%s%d", c ? "," : "", h->el_from_idx[h->M + 1][c]);
  printf("\n");
}

/* the bands of one envelope: per HMM node the pn bands, per CM state i/j bands and a wsum of
 * its d bands */
static void dump_bands(CM_t *cm, const char *tag)
{
  CP9Bands_t *b = cm->cp9b;
  int k, v, jp;
  for (k = 0; k <= b->hmm_M; k++)
    printf("%s\tpn\t%d\t%d,%d\t%d,%d\t%d,%d\n", tag, k, b->pn_min_m[k], b->pn_max_m[k], b->pn_min_i[k], b->pn_max_i[k],
           b->pn_min_d[k], b->pn_max_d[k]);
  for (v = 0; v < cm->M; v++) {
    wsum_t w = {0, 0};
    for (jp = 0; jp <= b->jmax[v] - b->jmin[v]; jp++) {
      ws_add(&w, (uint32_t) b->hdmin[v][jp]);
      ws_add(&w, (uint32_t) b->hdmax[v][jp]);
    }
    printf("%s\tst\t%d\t%d,%d\t%d,%d\t%016llx\n", tag, v, b->imin[v], b->imax[v], b->jmin[v], b->jmax[v],
           (unsigned long long) w.h);
  }
  if (g_pass != PLI_PASS_STD_ANY) {
    printf("%s\ttr\t%08x,%08x\t%d,%d,%d,%d\t%d,%d\t%d,%d\t", tag, fbits(b->thresh1), fbits(b->thresh2), b->sp1, b->sp2,
           b->ep1, b->ep2, b->Rmarg_imin, b->Rmarg_imax, b->Lmarg_jmin, b->Lmarg_jmax);
    for (v = 0; v <= cm->M; v++) printf("%x", b->Jvalid[v] | b->Lvalid[v] << 1 | b->Rvalid[v] << 2 | b->Tvalid[v] << 3);
    printf("\n");
  }
}

/* pli_mxsize_limit_from_W() is static in cm_pipeline.c */
static float mxsize_limit_from_W(int W)
{
  float mxsize;
  mxsize  = (float) W - (float) DEFAULT_HB_MXSIZE_MIN_W;
  mxsize /= (float) DEFAULT_HB_MXSIZE_MAX_W  - (float) DEFAULT_HB_MXSIZE_MIN_W;
  mxsize *= (float) DEFAULT_HB_MXSIZE_MAX_MB - (float) DEFAULT_HB_MXSIZE_MIN_MB;
  mxsize += (float) DEFAULT_HB_MXSIZE_MIN_MB;
  mxsize = ESL_MIN(mxsize, DEFAULT_HB_MXSIZE_MAX_MB);
  mxsize = ESL_MAX(mxsize, DEFAULT_HB_MXSIZE_MIN_MB);
  return mxsize;
}

static void print_tree(Parsetree_t *tr)
{
  int x;
  printf("tr\t%d", tr->n);
  for (x = 0; x < tr->n; x++)
    printf("\t%d,%d,%d,%d,%d,%d,%d", tr->emitl[x], tr->emitr[x], tr->state[x], tr->nxtl[x], tr->nxtr[x], tr->prv[x], tr->mode[x]);
  printf("\n");
}

/* one envelope start..stop of dsq: bands, then a scan or scan and alignments */
static void envelope(CM_t *cm, int cmd, ESL_DSQ *dsq, int64_t L, const char *sqname, char strand, int64_t start, int64_t stop,
                     double tau, int inside, int null3, float cutoff)
{
  char errbuf[eslERRBUFSIZE];
  char tag[1024];
  float mxsize = mxsize_limit_from_W(cm->W);
  float Mb = 0.;
  double save_tau = cm->tau;
  int status, h;
  snprintf(tag, sizeof(tag), "%s\t%s\t%c\t%" PRId64 "\t%" PRId64, cm->name, sqname, strand, start, stop);
  cm->tau = tau;
  int trunc = (g_pass != PLI_PASS_STD_ANY);
  float save_thresh1 = cm->cp9b->thresh1, save_thresh2 = cm->cp9b->thresh2;
  status = cp9_IterateSeq2Bands(cm, errbuf, dsq, start, stop, g_pass, mxsize, TRUE, FALSE, FALSE, TRUE, 0.05, &Mb);
  printf("env\t%s\t%d\t%08x\t%08x\t%016llx\n", tag, status, fbits(Mb), fbits(mxsize), dbits(cm->tau));
  if (status == eslERANGE) { cm->tau = save_tau; cm->cp9b->thresh1 = save_thresh1; cm->cp9b->thresh2 = save_thresh2; return; }
  if (status != eslOK) cm_Fail("bands: %s", errbuf);
  if (cmd == 'b') { dump_bands(cm, tag); cm->tau = save_tau; cm->cp9b->thresh1 = save_thresh1; cm->cp9b->thresh2 = save_thresh2; return; }

  CM_TOPHITS *th = cm_tophits_Create();
  float sc = IMPOSSIBLE;
  int64_t envi = -1, envj = -1;
  char smode = TRMODE_J;
  if (trunc && (cmd == 'a' || inside))
    status = FTrInsideScanHB(cm, errbuf, cm->trhb_mx, mxsize, g_pass, dsq, start, stop, cutoff, th, null3, 0., &envi, &envj, &smode, &sc);
  else if (trunc)
    status = TrCYKScanHB(cm, errbuf, cm->trhb_mx, mxsize, g_pass, dsq, start, stop, cutoff, th, null3, 0., &envi, &envj, &smode, &sc);
  else if (cmd == 'a' || inside)
    status = FastFInsideScanHB(cm, errbuf, cm->hb_mx, mxsize, dsq, start, stop, cutoff, th, null3, 0., &envi, &envj, &sc);
  else
    status = FastCYKScanHB(cm, errbuf, cm->hb_mx, mxsize, dsq, start, stop, cutoff, th, null3, 0., &envi, &envj, &sc);
  if (status != eslOK) cm_Fail("scan: %s", errbuf);
  printf("scan\t%s\t%08x\t%" PRId64 "\t%" PRId64, tag, fbits(sc), envi, envj);
  if (trunc) printf("\t%d", smode);
  printf("\n");
  for (h = 0; h < th->N; h++) {
    CM_HIT *hit = &th->unsrt[h];
    printf("hit\t%s\t%" PRId64 "\t%" PRId64 "\t%d\t%08x\t%.4f", tag, hit->start, hit->stop, hit->root, fbits(hit->score), hit->score);
    if (trunc) printf("\t%d", hit->mode);
    printf("\n");
  }
  if (cmd == 'a' && th->N > 0) {
    CP9Bands_t *scan_cp9b = cp9_CloneBands(cm->cp9b, errbuf);
    for (h = 0; h < th->N; h++) {
      CM_HIT *hit = &th->unsrt[h];
      if (h > 0) { FreeCP9Bands(cm->cp9b); cm->cp9b = cp9_CloneBands(scan_cp9b, errbuf); }
      cp9_ShiftCMBands(cm, hit->start, hit->stop, trunc);
      int Lh = hit->stop - hit->start + 1;
      /* as pli_align_hit(): a digital copy of the hit, with sentinels */
      ESL_SQ *sq2aln = esl_sq_CreateDigitalFrom(cm->abc, "seq", dsq + hit->start - 1, Lh, NULL, NULL, NULL);
      ESL_DSQ *sub = sq2aln->dsq;
      Parsetree_t *tr = NULL;
      char *ppstr = NULL;
      float asc = 0., avgpp = 0., totmb = 0.;
      int optacc = 1;
      char amode = TRMODE_J;
      float amx = g_amx > 0. ? g_amx : mxsize;
      if (trunc) {
        status = cm_TrAlignSizeNeededHB(cm, errbuf, Lh, amx, FALSE, TRUE, NULL, NULL, NULL, NULL, &totmb, NULL);
        if (status == eslOK)
          status = cm_TrAlignHB(cm, errbuf, sub, Lh, amx, hit->mode, g_pass, TRUE, FALSE, cm->trhb_mx, cm->trhb_shmx,
                                cm->trhb_omx, cm->trhb_emx, NULL, &ppstr, &tr, &amode, &avgpp, &asc);
        if (status == eslERANGE) {
          optacc = 0;
          status = cm_TrAlignSizeNeededHB(cm, errbuf, Lh, 2 * amx, FALSE, FALSE, NULL, NULL, NULL, NULL, &totmb, NULL);
          if (status == eslOK)
            status = cm_TrAlignHB(cm, errbuf, sub, Lh, 2 * amx, hit->mode, g_pass, FALSE, FALSE, cm->trhb_mx, cm->trhb_shmx,
                                  cm->trhb_omx, cm->trhb_emx, NULL, NULL, &tr, &amode, NULL, &asc);
        }
      }
      else {
        status = cm_AlignSizeNeededHB(cm, errbuf, Lh, amx, FALSE, TRUE, NULL, NULL, NULL, NULL, &totmb, NULL);
        if (status == eslOK)
          status = cm_AlignHB(cm, errbuf, sub, Lh, amx, TRUE, FALSE, cm->hb_mx, cm->hb_shmx, cm->hb_omx, cm->hb_emx, NULL,
                              &ppstr, &tr, &avgpp, &asc);
        if (status == eslERANGE) {
          optacc = 0;
          status = cm_AlignSizeNeededHB(cm, errbuf, Lh, 2 * amx, FALSE, FALSE, NULL, NULL, NULL, NULL, &totmb, NULL);
          if (status == eslOK)
            status = cm_AlignHB(cm, errbuf, sub, Lh, 2 * amx, FALSE, FALSE, cm->hb_mx, cm->hb_shmx, cm->hb_omx, cm->hb_emx, NULL,
                                NULL, &tr, NULL, &asc);
        }
      }
      if (status == eslERANGE) { /* Infernal's pipeline stops here ("shouldn't happen") */
        printf("toobig\t%s\t%" PRId64 "\t%" PRId64 "\t%08x\n", tag, hit->start, hit->stop, fbits(totmb));
        esl_sq_Destroy(sq2aln);
        continue;
      }
      if (status != eslOK) cm_Fail("align: %s", errbuf);
      printf("aln\t%s\t%" PRId64 "\t%" PRId64 "\t%d\t%08x\t%08x\t%08x\t%s", tag, hit->start, hit->stop, optacc, fbits(asc), fbits(avgpp),
             fbits(totmb), ppstr ? ppstr : "-");
      if (trunc) printf("\t%d", amode);
      printf("\n");
      print_tree(tr);
      FreeParsetree(tr);
      free(ppstr);
      esl_sq_Destroy(sq2aln);
    }
    FreeCP9Bands(scan_cp9b);
  }
  cm_tophits_Destroy(th);
  cm->tau = save_tau;
  cm->cp9b->thresh1 = save_thresh1;
  cm->cp9b->thresh2 = save_thresh2;
}

static void run_seqs(CM_t *cm, int cmd, const char *seqfile, double tau, int win, int inside, int null3, float cutoff)
{
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ *sq = esl_sq_CreateDigital(cm->abc);
  int s, status;
  if (esl_sqfile_OpenDigital(cm->abc, seqfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) cm_Fail("open %s", seqfile);
  while ((status = esl_sqio_Read(sqfp, sq)) == eslOK) {
    for (s = 0; s < 2; s++) {
      if (s == 1) esl_sq_ReverseComplement(sq);
      if (sq->n == 0) continue;
      if (win <= 0) envelope(cm, cmd, sq->dsq, sq->n, sq->name, s ? '-' : '+', 1, sq->n, tau, inside, null3, cutoff);
      else {
        int64_t st;
        for (st = 1; st <= sq->n; st += (win + 1) / 2) {
          int64_t en = ESL_MIN(st + win - 1, sq->n);
          envelope(cm, cmd, sq->dsq, sq->n, sq->name, s ? '-' : '+', st, en, tau, inside, null3, cutoff);
          if (en == sq->n) break;
        }
      }
    }
    esl_sq_Reuse(sq);
  }
  if (status != eslEOF) cm_Fail("reading %s", seqfile);
  esl_sqfile_Close(sqfp);
  esl_sq_Destroy(sq);
}

static void usage(void)
{
  fprintf(stderr, "usage: cmref_hb sizes\n"
                  "       cmref_hb cp9 [-g] MODELS.cm\n"
                  "       cmref_hb bands|scan|align [-g] [--tau X] [--win N] [--pass P] [--inside] [--null3] [-T BITS] MODELS.cm SEQS.fa\n");
  exit(1);
}

int main(int argc, char **argv)
{
  int glocal = 0, i, inside = 0, null3 = 0, win = 0, cmd;
  double tau = 5e-6;
  float cutoff = 0.;
  if (argc < 2) usage();
  if (strcmp(argv[1], "sizes") == 0) {
    printf("sizeof_CM_HB_MX\t%zu\nsizeof_CM_HB_SHADOW_MX\t%zu\nsizeof_CM_HB_EMIT_MX\t%zu\n", sizeof(CM_HB_MX), sizeof(CM_HB_SHADOW_MX), sizeof(CM_HB_EMIT_MX));
    printf("sizeof_CM_TR_HB_MX\t%zu\nsizeof_CM_TR_HB_SHADOW_MX\t%zu\nsizeof_CM_TR_HB_EMIT_MX\t%zu\n", sizeof(CM_TR_HB_MX), sizeof(CM_TR_HB_SHADOW_MX),
           sizeof(CM_TR_HB_EMIT_MX));
    return 0;
  }
  if      (strcmp(argv[1], "cp9") == 0)   cmd = 'c';
  else if (strcmp(argv[1], "bands") == 0) cmd = 'b';
  else if (strcmp(argv[1], "scan") == 0)  cmd = 's';
  else if (strcmp(argv[1], "align") == 0) cmd = 'a';
  else usage();
  int nfiles = (cmd == 'c') ? 1 : 2;
  if (argc < 2 + nfiles) usage();
  for (i = 2; i < argc - nfiles; i++) {
    if      (strcmp(argv[i], "-g") == 0)       glocal = 1;
    else if (strcmp(argv[i], "--inside") == 0) inside = 1;
    else if (strcmp(argv[i], "--null3") == 0)  null3 = 1;
    else if (strcmp(argv[i], "--tau") == 0 && i + 1 < argc - nfiles) tau = atof(argv[++i]);
    else if (strcmp(argv[i], "--win") == 0 && i + 1 < argc - nfiles) win = atoi(argv[++i]);
    else if (strcmp(argv[i], "-T") == 0 && i + 1 < argc - nfiles)    cutoff = atof(argv[++i]);
    else if (strcmp(argv[i], "--amx") == 0 && i + 1 < argc - nfiles) g_amx = atof(argv[++i]);
    else if (strcmp(argv[i], "--pass") == 0 && i + 1 < argc - nfiles) g_pass = atoi(argv[++i]);
    else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
  }

  impl_Init();
  init_ilogsum();
  FLogsumInit();
  p7_FLogsumInit();

  char errbuf[eslERRBUFSIZE];
  CM_FILE *cmfp = NULL;
  ESL_ALPHABET *abc = NULL;
  CM_t *cm = NULL;
  int status;
  if (cm_file_Open(argv[argc - nfiles], NULL, FALSE, &cmfp, errbuf) != eslOK) cm_Fail("open: %s", errbuf);
  while ((status = cm_file_Read(cmfp, TRUE, &abc, &cm)) == eslOK) {
    configure(cm, glocal);
    if (cmd == 'c') {
      dump_cp9(cm, cm->cp9);
      if (g_pass != PLI_PASS_STD_ANY) {
        int idx, v;
        dump_cp9(cm, cm->Lcp9);
        dump_cp9(cm, cm->Rcp9);
        dump_cp9(cm, cm->Tcp9);
        for (idx = 0; idx < NTRPENALTY; idx++)
          for (v = 0; v < cm->M; v++)
            printf("trp\t%d\t%d\t%08x\t%08x\n", idx, v, fbits(cm->trp->g_ptyAA[idx][v]), fbits(cm->trp->l_ptyAA[idx][v]));
      }
    }
    else run_seqs(cm, cmd, argv[argc - 1], tau, win, inside, null3, cutoff);
    FreeCM(cm);
  }
  if (status != eslEOF) cm_Fail("read: %s", cmfp->errbuf);
  cm_file_Close(cmfp);
  esl_alphabet_Destroy(abc);
  return 0;
}
