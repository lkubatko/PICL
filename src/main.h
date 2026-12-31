#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <stddef.h>
#include <memory.h>
#include <assert.h>

#define MAXPASS 5
#define SMAXPASS 5
#define DELTA 0.00001
#define SDELTA 0.0001
#define FTOL 0.00001

extern int ntaxa, nspecies, nseq, nsite, nquarts, num_unique_quarts, num_unique, include_gaps, num_no_gaps, verbose, model, ncat, random_tree;
extern int anneal, anneal_bl, user_bl, max_it, mult_iter, num_reject, max_it_bl, test_increment, seedj, seedk;

extern double ci, max_cl, curr_anneal_lik, b1opt, prob_bound;
extern float alpha, lambda, theta, beta, mu, ratepar, invpar;

extern int *parents, *parents_temp, *ppTwoRow[2], *ppTwoRow_temp[2], *ppTwoRow_best[2], *ppTwoRow_best_orig[2], *ppTwoRowQuart[2], *filled_ind, *seq_counter, *qvec, *site_counter;
extern int **ppBase_full, **ppBase, **ppBase_unique, **ppSp_assign, **ppNodeChildren, **ppNodeChildrenLeftQuart, **ppNodeChildrenRightQuart;
extern int pattern_index[16][16];

extern double *TimeVec, *TimeVec_temp, *TimeVec_init, *TimeVec_best, *TimeVec_best_orig, *rvals, *TimeVecQuart, **ppLengthMat, **ppMatrix;
extern double smat[10][10],amat[12][12];
extern double base_weight_table[15][4];

extern FILE *out, *pt, *boot;

typedef char naym[16000];

struct Node {
  char *iTree;
  int first_hit;
  double max_lik;
  int times_hit;
  int loc_ppTR;
  struct Node *Next;
};

typedef struct Node *Link;


struct CLquart {
  double spprobs[15];
  int ncherries;
  double *t1;
  double *t2;
  double *t3;
};
/* site patterns are ordered in spprobs as:
   0=xxxx, 1=xxxy, 2=xxyx, 3=xyxx, 4=yxxx, 5=xyxy, 6=yxxy, 7=xxyy,
   8=xyxz, 9=xyzx, 10=yxxz, 11=yxzx, 12=xxyz, 13=yzxx, 14=xyzw
   NOTE: this is not the same numbering as q[] in the likelihood functions */

typedef struct CLquart CLq;

typedef struct {
    double weight[4];  // weights for A, C, G, T
} BaseWeights;

extern Link Head, currenttree;
extern naym *taxname, *speciesname, *psname;
extern naym **assignment_vector;
extern CLq **StoreQuarts;

/* in main.c */
//long int random_seed();
int MemAlloc();
void transfer(char **cbase, int **nbase, int pres_loc, int trans_length);
int same_seq_name(const char *a, const char *b);
naym* getSequenceData(FILE *infile);
void unique_sites();

/* in randomtree.c */
int find_parentr(int target);
int find_genr(int current_node);
void build_random_tree(int seed1, int seed2);
double compute_times(int node);

/* in tree.c */
int FindParentI(int target);
int NextNode(int next);
double ReadLength(FILE *fp);
int AddToNode(int current,int next,int last_tip,FILE *fp,double read_length);
int FindLastOpen(int current);
int CloseBack(int open, int current, int last_char, int last_tipp, FILE *fp, double read_length);
double ReadTree(FILE *fp);
double FindTotalTime();
void CalcTimeVec(double total, double rate);

/* in compare.c */
void write_species_tree(int node, int previous_node);
void write_species_tree_out(int node, int previous_node);
void write_species_tree_out_file(int node, int previous_node);
void write_species_tree_boot(int node, int previous_node);
void print_PHYLIP();
void remove_CONSTANT();
void remove_CONSTANT_MSNP();
unsigned long long binomial(int n, int k);
unsigned long long subset_to_index(int a, int b, int c, int d);
void index_to_subset(unsigned long long index, int *a, int *b, int *c, int *d, int n);

/* in complik.c */
int find_parent(int target);
int find_parent_scan(int target);
int IsCherry(int q, int r);
int IsCherryQuartet(int q, int r, int w, int x);
int CountCherries(int q, int r, int s, int t);
int find_gen(int current_node);
void make_indmat();
int FindMRCA(int q, int r);
void AllMyChildrenLeftQuartLeft(int mynode);
void AllMyChildrenRightQuartetLeft(int mynode);
void AllMyChildrenLeftQuartRight(int mynode);
void AllMyChildrenRightQuartetRight(int mynode);
void AllMyChildrenQuartet(int mynode);
void FindDupQuarts(int is_symm, double spcounts[15], int slot_marker);
int GetQuartetTree(int tax1, int tax2, int tax3, int tax4, int OrderedVec[5]);
void CountQuartetSitePatterns(int tax1, int tax2, int tax3, int tax4, double pvec[15]);
void InvalidateQuartetSitePatternCache(void);
double SymmetricQuartetLikelihood(int nn);
double AsymmetricQuartetLikelihood(int nn);
double SymmetricQuartetLikelihood_msnp(int nn);
double AsymmetricQuartetLikelihood_msnp(int nn);
double SymmetricQuartetLikelihood_ratevar(int nn);
double AsymmetricQuartetLikelihood_ratevar(int nn);
double GetCompLik();
void SymmetricQuartetLikelihoodDerivatives(int nn, int blswitch, double *symders);
void AsymmetricQuartetLikelihoodDerivatives(int nn, int blswitch, double *asymders);
void GetCompLikDerivatives(int optnode, double *ders);
double GetCompLik_msnp();
double GetCompLik_ratevar();
void GetRateParams();
void swap(int *a, int *b);
void sort4(int arr[]);

/* in complik_genetree.c */
double tpii(double brlen);
double tpij(double brlen);
double QuartetLikelihood_genetree(int nn);
double GetCompLik_genetree();

/* in complik_popvar.c */
double SymmetricQuartetLikelihood_popvar(int nn);
double AsymmetricQuartetLikelihood_popvar(int nn);
double GetCompLik_popvar();

/* in nodeopt.c */
void AllMyChildrenLeft(int mynode);
void AllMyChildrenRight(int mynode);
void AllMyChildren(int mynode);
double GetDerCompLik(int mynode);
double GetCompMOM(int ltax1, int ltax2, int ltax3, int ltax4, int issymmetric, int whichtau);
double GetMomentEstimate(int mynode);

/* in anneal.c */
void anneal_full();
void anneal_msnp();
void anneal_ratevar();
void bl_anneal_full();
void bl_uphill_full();
void bl_anneal_msnp(); 
void bl_uphill_msnp();
void bl_anneal_ratevar();
void bl_uphill_ratevar();
void anneal_genetree();
void bl_anneal_genetree();
void bl_uphill_genetree();

/* in anneal_popvar.c */
void anneal_full_popvar();
void bl_anneal_full_popvar();
void bl_uphill_full_popvar();

/* in boot.c */
void bootstrap(int nrep, double init_beta);

/* in boot_times.c */
void boot_times(int nrep, const char *bootdata_file);

/* in opt.c */
void OptAlpha();
void OptTimeQuick(int node, int reps);
void OptAllTimes(int quick, int max, double tol);

/* in trbldg.c */
void trbldg();
void RootUpdate();
void RescaleTree();

/* in trbldg_ratevar.c */
void trbldg_ratevar();
void RescaleTree_ratevar(); 

/* in trbldg_msnp.c */
void trbldg_msnp();
void RescaleTree_msnp();

/* in trbldg_genetree.c */
void trbldg_genetree();   
void RescaleTree_genetree();

/* in treebldg_popvar.c */
void RootUpdate_popvar();
void trbldg_popvar();   
void RescaleTree_popvar();
