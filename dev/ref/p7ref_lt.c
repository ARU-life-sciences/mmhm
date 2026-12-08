/* p7ref longtarget: nhmmer's per-window pipeline, stage by stage (included by p7ref.c).
 *
 * The stages of p7_Pipeline_LongTarget() are static functions in p7_pipeline.c, so they are
 * copied here verbatim (FM-index branches removed) with print hooks added; every filter and
 * DP routine they call is HMMER's own. Each window is also run through the real
 * p7_Pipeline_LongTarget() on its own copy of the model, and the hits of the two runs must
 * agree, which checks the copy. The window loop is nhmmer's serial_loop() (esl_sqio_ReadWindow
 * and esl_sq_ReverseComplement), with nhmmer's default settings.
 *
 * Lines (TSV, model and sequence names first, then the strand and the block's start):
 *   ssv    threshold byte, raw SSV windows n:k:length
 *   mwin   windows after extension and merging, n:length
 *   msv    per merged window: n length nullsc usc P(float) pass
 *   bias   (bias filter on) n length filtersc P(double) pass
 *   vit    n length filtersc threshold, raw Viterbi windows n:k, final windows n:length
 *   fwd    window_start length fwdsc P pass
 *   dom    per domain: ienv jenv iali jali hmmfrom hmmto envsc domcorrection oasc
 *   hit    per hit: ienv jenv iali jali (sequence coordinates) score lnP bias
 *   rfv    wsum of the Forward match odds after the block
 * then, per model, the final list after E-values, duplicate removal and thresholding:
 *   final  name iali jali lnP flags
 */

#include <math.h>
#include "esl_exponential.h"
#include "esl_gumbel.h"

#define NHMMER_MAX_RESIDUE_COUNT (1024 * 256)  /* nhmmer.c */

typedef struct {
  ESL_SQ      *tmpseq;
  P7_BG       *bg;
  P7_OPROFILE *om;
  float       *scores;
  float       *fwd_emissions_arr;
} LT_OBJS;

static uint64_t dbits(double d) { uint64_t u; memcpy(&u, &d, 8); return u; }

static char lt_pre[1024]; /* model, seq, strand, block start */

static void lt_windows(const char *tag, P7_HMM_WINDOWLIST *wl, int with_k)
{
  printf("%s\t%s\t%d", tag, lt_pre, wl->count);
  for (int i = 0; i < wl->count; i++) {
    if (with_k) printf("\t%" PRId64 ":%d:%d", wl->windows[i].n, wl->windows[i].k, wl->windows[i].length);
    else        printf("\t%" PRId64 ":%d", wl->windows[i].n, wl->windows[i].length);
  }
  printf("\n");
}

static uint64_t rfv_sum(const P7_OPROFILE *om)
{
  wsum_t w = {0, 0};
  for (int x = 0; x < om->abc->Kp; x++) ws_f(&w, (const float *) om->rfv[x], p7O_NQF(om->M) * 4);
  return w.h;
}

/* p7_pli_postViterbi_LongTarget, verbatim but for the print hooks */
static int
lt_postViterbi(P7_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, P7_TOPHITS *hitlist, const P7_SCOREDATA *data,
    int64_t seqidx, int window_start, int window_len, ESL_DSQ *subseq,
    int64_t seq_start, char *seq_name, char *seq_source, char* seq_acc, char* seq_desc, int seq_len,
    int complementarity, int *overlap, LT_OBJS *pli_tmp)
{
  P7_DOMAIN *dom = NULL;
  P7_HIT    *hit = NULL;
  float fwdsc, nullsc, filtersc, bias_filtersc, seq_score;
  double P;
  int d, status;
  ESL_DSQ *dsq_holder;
  int env_len, ali_len;
  float bitscore, dom_bias, dom_score;
  double dom_lnP;
  int F3_L = ESL_MIN( window_len,  pli->B3);

  p7_bg_SetLength(bg, window_len);
  p7_bg_NullOne  (bg, subseq, window_len, &nullsc);
  if (pli->do_biasfilter) {
    p7_bg_FilterScore(bg, subseq, window_len, &bias_filtersc);
    bias_filtersc -= nullsc;
  } else {
    bias_filtersc = 0;
  }
  p7_oprofile_ReconfigRestLength(om, window_len);
  p7_ForwardParser(subseq, window_len, om, pli->oxf, &fwdsc);
  filtersc =  nullsc + (bias_filtersc * ( F3_L>window_len ? 1.0 : (float)F3_L/window_len) );
  seq_score = (fwdsc - filtersc) / eslCONST_LOG2;
  P = esl_exp_surv(seq_score,  om->evparam[p7_FTAU],  om->evparam[p7_FLAMBDA]);
  printf("fwd\t%s\t%d\t%d\t%08x\t%016llx\t%d\n", lt_pre, window_start, window_len, fbits(fwdsc),
         (unsigned long long) dbits(P), !(P > pli->F3));
  if (P > pli->F3 ) return eslOK;

  pli->pos_past_fwd += window_len - *overlap;
  *overlap = -1;

  esl_sq_SetName     (pli_tmp->tmpseq, seq_name);
  esl_sq_SetSource   (pli_tmp->tmpseq, seq_source);
  esl_sq_SetAccession(pli_tmp->tmpseq, seq_acc);
  esl_sq_SetDesc     (pli_tmp->tmpseq, seq_desc);
  pli_tmp->tmpseq->L = seq_len;
  pli_tmp->tmpseq->n = window_len;
  dsq_holder = pli_tmp->tmpseq->dsq;
  pli_tmp->tmpseq->dsq = subseq;

  p7_omx_GrowTo(pli->oxb, om->M, 0, window_len);
  p7_BackwardParser(subseq, window_len, om, pli->oxf, pli->oxb, NULL);

  status = p7_domaindef_ByPosteriorHeuristics(pli_tmp->tmpseq, NULL, om, pli->oxf, pli->oxb, pli->fwd, pli->bck, pli->ddef, bg, TRUE,
                                              pli_tmp->bg, (pli->do_null2?pli_tmp->scores:NULL), pli_tmp->fwd_emissions_arr);
  pli_tmp->tmpseq->dsq = dsq_holder;
  if (status != eslOK) ESL_FAIL(status, pli->errbuf, "domain definition workflow failure");
  if (pli->ddef->nregions   == 0)  return eslOK;
  if (pli->ddef->nenvelopes == 0)  return eslOK;

  for (d = 0; d < pli->ddef->ndom; d++)
  {
      dom = pli->ddef->dcl + d;
      printf("dom\t%s\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%d\t%d\t%08x\t%08x\t%08x\n", lt_pre,
             dom->ienv, dom->jenv, dom->iali, dom->jali, dom->ad->hmmfrom, dom->ad->hmmto,
             fbits(dom->envsc), fbits(dom->domcorrection), fbits(dom->oasc));
      env_len = dom->jenv - dom->ienv + 1;
      ali_len = dom->jali - dom->iali + 1;
      bitscore = dom->envsc ;
      if (ali_len < 8) {
        p7_alidisplay_Destroy(dom->ad);
        continue;
      }
      bitscore -= 2 * log(2. / (env_len+2)) ;
      bitscore += 2 * log(2. / (om->max_length+2)) ;
      bitscore -=  (env_len-ali_len)                            * log((float)env_len / (env_len+2));
      bitscore +=  (ESL_MAX(om->max_length, env_len) - ali_len) * log((float)om->max_length / (float) (om->max_length+2));

      dom_bias   = dom->domcorrection;
      p7_bg_SetLength(bg, ESL_MAX(om->max_length, env_len));
      p7_bg_NullOne  (bg, subseq, ESL_MAX(om->max_length, env_len), &nullsc);
      dom_score  = (bitscore - (nullsc))  / eslCONST_LOG2;
      dom_lnP   = esl_exp_logsurv(dom_score, om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]);

      p7_tophits_CreateNextHit(hitlist, &hit);
      hit->ndom        = 1;
      hit->best_domain = 0;
      hit->window_length = om->max_length;
      hit->seqidx = seqidx;
      hit->subseq_start = seq_start;
      hit->dcl = malloc(sizeof(P7_DOMAIN));
      hit->dcl[0] = pli->ddef->dcl[d];
      hit->dcl[0].ad->L = seq_len;
      if (complementarity == p7_NOCOMPLEMENT) {
        hit->dcl[0].ienv       += seq_start + window_start - 2;
        hit->dcl[0].jenv       += seq_start + window_start - 2;
        hit->dcl[0].iali       += seq_start + window_start - 2;
        hit->dcl[0].jali       += seq_start + window_start - 2;
        hit->dcl[0].ad->sqfrom += seq_start + window_start - 2;
        hit->dcl[0].ad->sqto   += seq_start + window_start - 2;
      } else {
        hit->dcl[0].ienv       = seq_start - (window_start + hit->dcl[0].ienv) + 2;
        hit->dcl[0].jenv       = seq_start - (window_start + hit->dcl[0].jenv) + 2;
        hit->dcl[0].iali       = seq_start - (window_start + hit->dcl[0].iali) + 2;
        hit->dcl[0].jali       = seq_start - (window_start + hit->dcl[0].jali) + 2;
        hit->dcl[0].ad->sqfrom = seq_start - (window_start + hit->dcl[0].ad->sqfrom) + 2;
        hit->dcl[0].ad->sqto   = seq_start - (window_start + hit->dcl[0].ad->sqto) + 2;
      }
      hit->pre_score = bitscore  / eslCONST_LOG2;
      hit->pre_lnP   = esl_exp_logsurv (hit->pre_score,  om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]);
      hit->dcl[0].dombias  = dom_bias;
      hit->sum_score  = hit->score  = hit->dcl[0].bitscore = dom_score;
      hit->sum_lnP    = hit->lnP    = hit->dcl[0].lnP  = dom_lnP;
      esl_strdup(seq_name, -1, &(hit->name));
      if (seq_acc[0]  != '\0') esl_strdup(seq_acc,  -1, &(hit->acc));
      if (seq_desc[0] != '\0') esl_strdup(seq_desc, -1, &(hit->desc));
      printf("hit\t%s\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%08x\t%016llx\t%08x\t%08x\n", lt_pre,
             hit->dcl[0].ienv, hit->dcl[0].jenv, hit->dcl[0].iali, hit->dcl[0].jali, fbits(hit->score),
             (unsigned long long) dbits(hit->lnP), fbits(dom_bias), fbits(hit->pre_score));
  }
  return eslOK;
}

/* p7_pli_postSSV_LongTarget, verbatim but for the print hooks */
static int
lt_postSSV(P7_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, P7_TOPHITS *hitlist, const P7_SCOREDATA *data,
    int64_t seqidx, uint64_t window_start, int window_len, ESL_DSQ *subseq,
    uint64_t seq_start, char *seq_name, char *seq_source, char* seq_acc, char* seq_desc, int seq_len,
    float nullsc, float usc, int complementarity, P7_HMM_WINDOWLIST *vit_windowlist,
    LT_OBJS *pli_tmp)
{
  float filtersc, bias_filtersc, seq_score;
  double P;
  int i, overlap;
  uint64_t new_n;
  uint32_t new_len;
  int loc_window_len;
  int max_window_len = 80000;
  int overlap_len    = ESL_MIN(40000, om->max_length);
  int F1_L = ESL_MIN( window_len,  pli->B1);
  int F2_L = ESL_MIN( window_len,  pli->B2);

  if (pli->do_biasfilter) {
      p7_bg_SetLength(bg, window_len);
      p7_bg_FilterScore(bg, subseq, window_len, &bias_filtersc);
      bias_filtersc -= nullsc;
      filtersc =  nullsc + (bias_filtersc * (float)(( F1_L>window_len ? 1.0 : (float)F1_L/window_len)));
      seq_score = (usc - filtersc) / eslCONST_LOG2;
      P = esl_gumbel_surv(seq_score,  om->evparam[p7_MMU],  om->evparam[p7_MLAMBDA]);
      printf("bias\t%s\t%" PRIu64 "\t%d\t%08x\t%016llx\t%d\n", lt_pre, window_start, window_len, fbits(filtersc),
             (unsigned long long) dbits(P), !(P > pli->F1));
      if (P > pli->F1) return eslOK;
  } else {
    bias_filtersc = 0;
  }
  pli->pos_past_bias += window_len;
  loc_window_len = ESL_MIN(window_len,om->max_length);
  p7_bg_SetLength(bg, loc_window_len);
  p7_bg_NullOne  (bg, subseq, loc_window_len, &nullsc);
  filtersc =  nullsc + (bias_filtersc * ( F2_L>window_len ? 1.0 : (float)F2_L/window_len) );
  p7_oprofile_ReconfigRestLength(om, loc_window_len);
  p7_omx_GrowTo(pli->oxf, om->M, 0, window_len);
  p7_ViterbiFilter_longtarget(subseq, window_len, om, pli->oxf, filtersc, pli->F2, vit_windowlist);
  {
    float invP = esl_gumbel_invsurv(pli->F2, om->evparam[p7_VMU],  om->evparam[p7_VLAMBDA]);
    int16_t sc_thresh = (int) ceil ( ( (filtersc + (eslCONST_LOG2 * invP) + 3.0) * om->scale_w )
                - (float)om->xw[p7O_E][p7O_MOVE] - (float)om->xw[p7O_C][p7O_MOVE] + (float)om->base_w );
    printf("vit\t%s\t%" PRIu64 "\t%d\t%08x\t%d\t%d", lt_pre, window_start, window_len, fbits(filtersc), sc_thresh,
           vit_windowlist->count);
    for (i = 0; i < vit_windowlist->count; i++) printf("\t%" PRId64 ":%d", vit_windowlist->windows[i].n, vit_windowlist->windows[i].k);
  }
  p7_pli_ExtendAndMergeWindows (om, data, vit_windowlist, 0.5);
  for (i=0; i<vit_windowlist->count; i++) {
      if (vit_windowlist->windows[i].length > max_window_len) {
         new_n   = vit_windowlist->windows[i].n ;
         new_len = vit_windowlist->windows[i].length ;
         vit_windowlist->windows[i].length = max_window_len;
         do {
           int shift = max_window_len - overlap_len;
           new_n   +=  shift;
           new_len -=  shift;
           p7_hmmwindow_new(vit_windowlist, 0, new_n, 0, 0, ESL_MIN(max_window_len,new_len), 0.0, p7_NOCOMPLEMENT, new_len );
         } while (new_len > max_window_len);
      }
  }
  printf("\t%d", vit_windowlist->count);
  for (i = 0; i < vit_windowlist->count; i++) printf("\t%" PRId64 ":%d", vit_windowlist->windows[i].n, vit_windowlist->windows[i].length);
  printf("\n");

  overlap = 0;
  for (i=0; i<vit_windowlist->count; i++) {
    pli->pos_past_vit += vit_windowlist->windows[i].length;
    if (i>0)
      pli->pos_past_vit -= ESL_MAX(0,  vit_windowlist->windows[i-1].n + vit_windowlist->windows[i-1].length - vit_windowlist->windows[i].n );
    lt_postViterbi(pli, om, bg, hitlist, data, seqidx,
        window_start+vit_windowlist->windows[i].n-1, vit_windowlist->windows[i].length,
        subseq + vit_windowlist->windows[i].n - 1,
        seq_start, seq_name, seq_source, seq_acc, seq_desc, seq_len, complementarity, &overlap,
        pli_tmp);
    if (overlap == -1 && i<vit_windowlist->count-1) {
      overlap = ESL_MAX(0,  vit_windowlist->windows[i].n + vit_windowlist->windows[i].length - vit_windowlist->windows[i+1].n );
    } else {
      overlap = 0;
    }
    pli->ddef->ndom = 0;
  }
  return eslOK;
}

/* p7_Pipeline_LongTarget without the FM-index branches, with print hooks */
static int
lt_pipeline(P7_PIPELINE *pli, P7_OPROFILE *om, P7_SCOREDATA *data, P7_BG *bg, P7_TOPHITS *hitlist,
            int64_t seqidx, const ESL_SQ *sq, int complementarity)
{
  int i;
  float nullsc, usc, P, bias_filtersc;
  ESL_DSQ *subseq;
  P7_HMM_WINDOWLIST msv_windowlist;
  P7_HMM_WINDOWLIST vit_windowlist;
  P7_HMM_WINDOW    *window;
  LT_OBJS *pli_tmp;

  if (sq->n == 0) return eslOK;
  pli_tmp = malloc(sizeof(LT_OBJS));
  pli_tmp->tmpseq = NULL;
  pli_tmp->bg = p7_bg_Clone(bg);
  pli_tmp->om = p7_oprofile_Create(om->M, om->abc);
  pli_tmp->scores = malloc(sizeof(float) * om->abc->Kp * 4);
  pli_tmp->fwd_emissions_arr = malloc(sizeof(float) *  om->abc->Kp * (om->M+1));

  msv_windowlist.windows = NULL;
  vit_windowlist.windows = NULL;
  p7_hmmwindow_init(&msv_windowlist);
  p7_omx_GrowTo(pli->oxf, om->M, 0, om->max_length);
  p7_oprofile_ReconfigMSVLength(om, om->max_length);
  p7_SSVFilter_longtarget(sq->dsq, sq->n, om, pli->oxf, data, bg, pli->F1, &msv_windowlist);
  {
    float nsc;
    float invP = esl_gumbel_invsurv(pli->F1, om->evparam[p7_MMU],  om->evparam[p7_MLAMBDA]);
    p7_bg_SetLength(bg, om->max_length);
    p7_bg_NullOne  (bg, sq->dsq, om->max_length, &nsc);
    uint8_t sc_thresh = (int) ceil( ( ( nsc  + (invP * eslCONST_LOG2) + 3.0 )  * om->scale_b ) + om->base_b +  om->tec_b  + om->tjb_b );
    printf("ssv\t%s\t%d\t%d", lt_pre, sc_thresh, msv_windowlist.count);
    for (i = 0; i < msv_windowlist.count; i++)
      printf("\t%" PRId64 ":%d:%d", msv_windowlist.windows[i].n, msv_windowlist.windows[i].k, msv_windowlist.windows[i].length);
    printf("\n");
  }

  if ( msv_windowlist.count > 0 ) {
    p7_oprofile_GetFwdEmissionArray(om, bg, pli_tmp->fwd_emissions_arr);
    if (data->prefix_lengths == NULL)
      p7_hmm_ScoreDataComputeRest(om, data);
    p7_pli_ExtendAndMergeWindows (om, data, &msv_windowlist, 0);
    lt_windows("mwin", &msv_windowlist, 0);

    p7_hmmwindow_init(&vit_windowlist);
    pli_tmp->tmpseq = esl_sq_CreateDigital(om->abc);
    free (pli_tmp->tmpseq->dsq);

    for (i=0; i<msv_windowlist.count; i++){
      window =  msv_windowlist.windows + i ;
      subseq = sq->dsq + window->n - 1;
      p7_bg_SetLength(bg, window->length);
      p7_bg_NullOne  (bg, subseq, window->length, &nullsc);
      p7_bg_FilterScore(bg, subseq, window->length, &bias_filtersc);
      p7_oprofile_ReconfigMSVLength(om, window->length);
      p7_MSVFilter(subseq, window->length, om, pli->oxf, &usc);
      P = esl_gumbel_surv( (usc-nullsc)/eslCONST_LOG2,  om->evparam[p7_MMU],  om->evparam[p7_MLAMBDA]);
      printf("msv\t%s\t%" PRId64 "\t%d\t%08x\t%08x\t%08x\t%d\n", lt_pre, window->n, window->length, fbits(nullsc),
             fbits(usc), fbits(P), !(P > pli->F1));
      if (P > pli->F1 ) continue;
      pli->pos_past_msv += window->length;
      lt_postSSV(pli, om, bg, hitlist, data, seqidx, window->n, window->length, subseq,
            sq->start, sq->name, sq->source, sq->acc, sq->desc, -1, nullsc, usc, complementarity,
            &vit_windowlist, pli_tmp);
    }
    pli_tmp->tmpseq->dsq = NULL;
    esl_sq_Destroy(pli_tmp->tmpseq);
    free (vit_windowlist.windows);
  }
  if (msv_windowlist.windows != NULL) free (msv_windowlist.windows);
  p7_bg_Destroy(pli_tmp->bg);
  p7_oprofile_Destroy(pli_tmp->om);
  free(pli_tmp->scores);
  free(pli_tmp->fwd_emissions_arr);
  free(pli_tmp);
  return eslOK;
}

/* hits [n0, th->N) of the copy and the real pipeline must agree */
static void lt_check(P7_TOPHITS *a, P7_TOPHITS *b, int n0a, int n0b)
{
  if (a->N - n0a != b->N - n0b) { fprintf(stderr, "p7ref longtarget: hit count differs from p7_Pipeline_LongTarget (%s)\n", lt_pre); exit(3); }
  for (int i = 0; i < a->N - n0a; i++) {
    P7_HIT *x = &a->unsrt[n0a + i], *y = &b->unsrt[n0b + i];
    if (x->dcl[0].iali != y->dcl[0].iali || x->dcl[0].jali != y->dcl[0].jali || x->dcl[0].ienv != y->dcl[0].ienv ||
        x->dcl[0].jenv != y->dcl[0].jenv || fbits(x->score) != fbits(y->score) || dbits(x->lnP) != dbits(y->lnP) ||
        fbits(x->dcl[0].dombias) != fbits(y->dcl[0].dombias)) {
      fprintf(stderr, "p7ref longtarget: hit %d differs from p7_Pipeline_LongTarget (%s)\n", i, lt_pre); exit(3);
    }
  }
}

static int lt_cmp_id(const void *a, const void *b)
{ int64_t x = ((const int64_t *) a)[0], y = ((const int64_t *) b)[0]; return (x > y) - (x < y); }

/* nhmmer's search of one model against every sequence of <seqfile>, as serial_loop() and the
 * post-processing in serial_master() run it (default options). */
static int lt_model(P7_HMM *hmm, const char *seqfile)
{
  ESL_ALPHABET *abc = (ESL_ALPHABET *) hmm->abc;
  if (hmm->max_length == -1) p7_Builder_MaxLength(hmm, p7_DEFAULT_WINDOW_BETA);
  P7_BG *bg = p7_bg_Create(abc), *bgR = p7_bg_Create(abc);
  P7_PROFILE *gm = p7_profile_Create(hmm->M, abc);
  P7_OPROFILE *om = p7_oprofile_Create(hmm->M, abc);
  p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);
  p7_oprofile_Convert(gm, om);
  P7_OPROFILE *omR = p7_oprofile_Copy(om);
  P7_SCOREDATA *sd = p7_hmm_ScoreDataCreate(om, NULL), *sdR = p7_hmm_ScoreDataCreate(om, NULL);
  P7_PIPELINE *pli = p7_pipeline_Create(NULL, om->M, 100, TRUE, p7_SEARCH_SEQS);
  P7_PIPELINE *pliR = p7_pipeline_Create(NULL, om->M, 100, TRUE, p7_SEARCH_SEQS);
  P7_TOPHITS *th = p7_tophits_Create(), *thR = p7_tophits_Create();
  P7_PIPELINE *pl[2] = { pli, pliR };
  for (int p = 0; p < 2; p++) {
    pl[p]->F1 = 0.02; pl[p]->F2 = 3e-3; pl[p]->F3 = 3e-5;
    pl[p]->B1 = 110; pl[p]->B2 = 240; pl[p]->B3 = 1000;
    pl[p]->strands = p7_STRAND_BOTH;
    pl[p]->block_length = NHMMER_MAX_RESIDUE_COUNT;
  }
  p7_pli_NewModel(pli, om, bg);
  p7_pli_NewModel(pliR, omR, bgR);
  printf("model\t%s\t%d\t%d\n", hmm->name, hmm->M, om->max_length);

  ESL_SQFILE *dbfp = NULL;
  if (esl_sqfile_OpenDigital(abc, seqfile, eslSQFILE_UNKNOWN, NULL, &dbfp) != eslOK) {
    fprintf(stderr, "p7ref: can't open %s\n", seqfile);
    return 1;
  }
  ESL_SQ *dbsq = esl_sq_CreateDigital(abc), *rc = esl_sq_CreateDigital(abc);
  int nalloc = 1024, nids = 0;
  int64_t *ids = malloc(sizeof(int64_t) * 2 * nalloc);
  int64_t resCnt = 0;
  int seq_id = 0;
  int wstatus = esl_sqio_ReadWindow(dbfp, 0, NHMMER_MAX_RESIDUE_COUNT, dbsq);
  while (wstatus == eslOK) {
    dbsq->idx = seq_id;
    p7_pli_NewSeq(pli, dbsq);
    resCnt += dbsq->n - dbsq->C;
    snprintf(lt_pre, sizeof(lt_pre), "%s\t%s\t+\t%" PRId64, hmm->name, dbsq->name, dbsq->start);
    int n0 = th->N, n0R = thR->N;
    lt_pipeline(pli, om, sd, bg, th, pli->nseqs, dbsq, p7_NOCOMPLEMENT);
    p7_Pipeline_LongTarget(pliR, omR, sdR, bgR, thR, pliR->nseqs, dbsq, p7_NOCOMPLEMENT, NULL, NULL, NULL);
    lt_check(th, thR, n0, n0R);
    printf("rfv\t%s\t%016llx\n", lt_pre, (unsigned long long) rfv_sum(om));
    p7_pipeline_Reuse(pli); p7_pipeline_Reuse(pliR);

    esl_sq_Copy(dbsq, rc);
    esl_sq_ReverseComplement(rc);
    snprintf(lt_pre, sizeof(lt_pre), "%s\t%s\t-\t%" PRId64, hmm->name, dbsq->name, dbsq->start);
    n0 = th->N; n0R = thR->N;
    lt_pipeline(pli, om, sd, bg, th, pli->nseqs, rc, p7_COMPLEMENT);
    p7_Pipeline_LongTarget(pliR, omR, sdR, bgR, thR, pliR->nseqs, rc, p7_COMPLEMENT, NULL, NULL, NULL);
    lt_check(th, thR, n0, n0R);
    printf("rfv\t%s\t%016llx\n", lt_pre, (unsigned long long) rfv_sum(om));
    p7_pipeline_Reuse(pli); p7_pipeline_Reuse(pliR);
    resCnt += rc->W;

    wstatus = esl_sqio_ReadWindow(dbfp, om->max_length, NHMMER_MAX_RESIDUE_COUNT, dbsq);
    if (wstatus == eslEOD) {
      if (nids == nalloc) { nalloc *= 2; ids = realloc(ids, sizeof(int64_t) * 2 * nalloc); }
      ids[2 * nids] = dbsq->idx; ids[2 * nids + 1] = dbsq->L; nids++;
      pli->nseqs++; pliR->nseqs++;
      esl_sq_Reuse(dbsq);
      wstatus = esl_sqio_ReadWindow(dbfp, 0, NHMMER_MAX_RESIDUE_COUNT, dbsq);
      seq_id++;
    }
  }
  esl_sqfile_Close(dbfp);

  p7_tophits_ComputeNhmmerEvalues(th, resCnt, om->max_length);
  p7_tophits_SortBySeqidxAndAlipos(th);
  for (int i = 0; i < th->N; i++) {
    int64_t key[2] = { th->hit[i]->seqidx, 0 };
    int64_t *e = bsearch(key, ids, nids, 2 * sizeof(int64_t), lt_cmp_id);
    th->hit[i]->dcl[0].ad->L = e ? e[1] : -1;
  }
  p7_tophits_RemoveDuplicates(th, pli->use_bit_cutoffs);
  p7_tophits_SortBySortkey(th);
  p7_tophits_Threshold(th, pli);
  for (int i = 0; i < th->N; i++) {
    P7_HIT *h = th->hit[i];
    printf("final\t%s\t%s\t%" PRId64 "\t%" PRId64 "\t%016llx\t%u\n", hmm->name, h->name, h->dcl[0].iali, h->dcl[0].jali,
           (unsigned long long) dbits(h->lnP), h->flags);
  }
  free(ids);
  esl_sq_Destroy(dbsq); esl_sq_Destroy(rc);
  p7_tophits_Destroy(th); p7_tophits_Destroy(thR);
  p7_pipeline_Destroy(pli); p7_pipeline_Destroy(pliR);
  p7_hmm_ScoreDataDestroy(sd); p7_hmm_ScoreDataDestroy(sdR);
  p7_oprofile_Destroy(om); p7_oprofile_Destroy(omR); p7_profile_Destroy(gm);
  p7_bg_Destroy(bg); p7_bg_Destroy(bgR);
  return 0;
}
