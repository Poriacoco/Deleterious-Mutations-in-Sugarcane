#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <omp.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define CHECK(e) do{if(!(e)){fprintf(stderr,"Check failed on line %d: %s\n",__LINE__,#e);exit(1);}}while(0)
enum { N=390, BLOCK=1024 };
static double ratio[N][BLOCK], total[N][N], dpSum[N];
static int shared[N][N];
static void accumulate(int m){
    #pragma omp parallel for schedule(dynamic,2)
    for(int i=0;i<N;i++){
        for(int j=i;j<N;j++){
            double sum=0;
            int n=0;
            #pragma omp simd reduction(+:sum,n)
            for(int k=0;k<m;k++){
                double a=ratio[i][k],b=ratio[j][k];
                int ok=(a>=0 && b>=0);
                sum += ok ? fabs(a-b) : 0;
                n+=ok;
            }
            total[i][j]+=sum;
            shared[i][j]+=n;
        }
    }
}
static int next_key(BGZF *file,kstring_t *s,int prev){
    int rc=bgzf_getline(file,'\n',s);
    if(rc==-1)return -1;
    CHECK(rc>6 && !strncmp(s->s,"Chr08\t",6));
    char *end;
    long x=strtol(s->s+6,&end,10);
    CHECK(*end=='\t' && x>prev && x<=62755067);
    return (int)x;
}
int main(int argc,char **argv){
    CHECK(argc==3);
    htsFile *in=bcf_open(argv[1],"r");CHECK(in);
    bcf_hdr_t *h=bcf_hdr_read(in);CHECK(h && bcf_hdr_nsamples(h)==N);
    BGZF *keys=bgzf_open(argv[2],"r");CHECK(keys);
    kstring_t key={0,0,NULL},src={0,0,NULL};
    int pos=next_key(keys,&key,0),prev=0,matched=0,block=0,raw=0,rc=0,mono=0;
    int ng=0,na=0,nd=0;
    int32_t *gt=NULL,*ad=NULL,*dp=NULL;
    bcf1_t *v=bcf_init();CHECK(v);
    while((rc=bcf_read(in,h,v))==0){
        raw++;
        CHECK(!v->errcode && v->rid>=0 && !strcmp(bcf_hdr_id2name(h,v->rid),"Chr08"));
        CHECK(v->n_allele==2 && v->pos+1>=prev);
        prev=v->pos+1;
        if(pos<0 || prev<pos)continue;
        CHECK(prev==pos && bcf_unpack(v,BCF_UN_STR)==0);
        src.l=0;
        CHECK(ksprintf(&src,"Chr08\t%d\t%s\t%s\t%s",pos,v->d.id,v->d.allele[0],v->d.allele[1])>=0);
        if(strcmp(key.s,src.s))continue;
        CHECK(bcf_get_genotypes(h,v,&gt,&ng)==2*N);
        CHECK(bcf_get_format_int32(h,v,"AD",&ad,&na)==2*N);
        CHECK(bcf_get_format_int32(h,v,"DP",&dp,&nd)==N);
        int n=0,ac=0;
        double sum=0;
        for(int i=0;i<N;i++){
            ratio[i][block]=-1;
            int a=gt[2*i],b=gt[2*i+1];
            if(a<0 || b<0 || bcf_gt_is_missing(a) || bcf_gt_is_missing(b))continue;
            int u=ad[2*i],w=ad[2*i+1];
            CHECK(u>=0 && w>=0 && (double)u+w>0 && dp[i]>=8);
            double r=w/((double)u+w);
            ratio[i][block]=r;
            dpSum[i]+=dp[i];sum+=r;n++;
            ac+=bcf_gt_allele(a)+bcf_gt_allele(b);
        }
        CHECK(n>=234 && sum/n>=0.05-1e-12 && sum/n<=0.95+1e-12);
        mono+=(ac==0 || ac==2*n);
        matched++;
        if(++block==BLOCK){accumulate(block);block=0;}
        pos=next_key(keys,&key,pos);
        if(matched%100000==0){fprintf(stderr,"matched %d\n",matched);fflush(stderr);}
    }
    CHECK(rc==-1 && pos==-1 && matched==644671 && raw==1859255 && mono==29);
    if(block)accumulate(block);
    FILE *st=fopen("sample_qc.tsv","w"), *f=fopen("pairs.tsv","w");
    CHECK(st && f);
    fprintf(st,"IID\tCalled\tMissingRate\tMeanDP\n");
    fprintf(f,"IID1\tIID2\tShared\tSumAbsDiff\tDistance\n");
    for(int i=0;i<N;i++){
        int ni=shared[i][i];CHECK(ni>0 && ni<=matched);
        fprintf(st,"%s\t%d\t%.15g\t%.15g\n",h->samples[i],ni,1.-(double)ni/matched,dpSum[i]/ni);
        for(int j=i+1;j<N;j++){
            int cnt=shared[i][j];CHECK(cnt>0 && cnt<=ni && cnt<=shared[j][j]);
            fprintf(f,"%s\t%s\t%d\t%.17g\t%.17g\n",h->samples[i],h->samples[j],cnt,total[i][j],total[i][j]/cnt);
        }
    }
    CHECK(!fclose(f) && !fclose(st) && !bgzf_close(keys) && !bcf_close(in));
    printf("source_rows=%d matched=%d GTpoly0=%d pairs=%d\n",raw,matched,mono,N*(N-1)/2);
    bcf_destroy(v);bcf_hdr_destroy(h);
    free(gt);free(ad);free(dp);free(key.s);free(src.s);
    return 0;
}
