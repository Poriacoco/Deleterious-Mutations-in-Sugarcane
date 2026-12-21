#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define OK(x) do {if(!(x)){fprintf(stderr,"line %d: %s\n",__LINE__,#x);exit(1);}}while(0)
enum {N,HET,AC,DP,GQ,NA,R,AR,AA,N16,A16,N20,A20,K};
static const char *group[]={"All","Sh","So","Ss","Srob"};
static const int size[]={390,237,49,103,1};

static void add(double *x,int a,int b,int d,int q,int u,int w){
    x[N]++; x[HET]+=a!=b; x[AC]+=a+b; x[DP]+=d; x[GQ]+=q;
    if(d>=16){x[N16]++;x[A16]+=a+b;}
    if(d>=20){x[N20]++;x[A20]+=a+b;}
    if(u>=0 && w>=0 && (double)u+w>0){
        x[NA]++; x[R]+=w/((double)u+w); x[AR]+=u; x[AA]+=w;
    }
}

static void val(kstring_t *s,double num,double den){
    if(den>0) OK(ksprintf(s,"\t%.8g",num/den)>=0);
    else OK(kputs("\tNA",s)>=0);
}

static void output(BGZF *out,kstring_t *s){
    OK(kputc('\n',s)>=0);
    OK(bgzf_write(out,s->s,s->l)==(ssize_t)s->l);
    s->l=0;
}

int main(int argc,char **argv){
    OK(argc==5 && strlen(argv[2])==390);
    htsFile *f=bcf_open(argv[1],"r");
    OK(f && hts_set_threads(f,5)==0);
    bcf_hdr_t *h=bcf_hdr_read(f);
    OK(h && bcf_hdr_nsamples(h)==390);
    int g[390],seen[5]={390,0,0,0,0};
    FILE *ids=fopen(argv[4],"r");
    OK(ids);
    char id[512];
    for(int i=0;i<390;i++){
        OK(fscanf(ids,"%511s",id)==1 && !strcmp(id,h->samples[i]));
        g[i]=argv[2][i]-'0'; OK(g[i]>=1 && g[i]<=4); seen[g[i]]++;
    }
    fclose(ids);
    for(int j=1;j<5;j++) OK(seen[j]==size[j]);
    char path[512];
    snprintf(path,sizeof(path),"%s.site_qc.tsv.gz",argv[3]);
    BGZF *out=bgzf_open(path,"w4");
    OK(out && bgzf_mt(out,3,64)==0);
    kstring_t s={0,0,NULL};
    const char *cols[]={"Called","CallRate","MissingRate","HetRate","MeanDP",
        "MeanGQ","AC","GT_AF","GT_MAF","AD_N","MeanAltRatio","PooledAltRatio",
        "N16","AC16","N20","AC20"};
    OK(kputs("#CHROM\tPOS\tID\tREF\tALT\tType",&s)>=0);
    for(int j=0;j<5;j++) for(int c=0;c<16;c++)
        OK(ksprintf(&s,"\t%s_%s",group[j],cols[c])>=0);
    output(out,&s);
    int32_t *gt=NULL,*dp=NULL,*gq=NULL,*ad=NULL;
    int ng=0,nd=0,nq=0,na=0,rc,count=0;
    bcf1_t *v=bcf_init(); OK(v);
    while((rc=bcf_read(f,h,v))==0){
        OK(!v->errcode && v->n_allele==2 && v->rid>=0);
        OK(!strcmp(bcf_hdr_id2name(h,v->rid),"Chr08"));
        int t=bcf_get_variant_types(v);
        const char *type=t==VCF_SNP?"SNP":t==VCF_INDEL?"Indel":t==VCF_MNP?"MNP":"Other";
        OK(bcf_get_genotypes(h,v,&gt,&ng)==780);
        OK(bcf_get_format_int32(h,v,"DP",&dp,&nd)==390);
        OK(bcf_get_format_int32(h,v,"GQ",&gq,&nq)==390);
        int nad=bcf_get_format_int32(h,v,"AD",&ad,&na);
        OK(nad==780 || nad==390 || nad==-3);
        double z[5][K]={{0}};
        for(int i=0;i<390;i++){
            int a=gt[2*i],b=gt[2*i+1];
            if(a<0 || b<0 || bcf_gt_is_missing(a) || bcf_gt_is_missing(b)) continue;
            a=bcf_gt_allele(a); b=bcf_gt_allele(b);
            OK(a<=1 && b<=1 && dp[i]>=8 && gq[i]>=20);
            int u=nad==780?ad[2*i]:-1,w=nad==780?ad[2*i+1]:-1;
            add(z[g[i]],a,b,dp[i],gq[i],u,w);
        }
        for(int j=1;j<5;j++) for(int k=0;k<K;k++) z[0][k]+=z[j][k];
        OK(ksprintf(&s,"Chr08\t%ld\t%s\t%s\t%s\t%s",(long)v->pos+1,
                    v->d.id,v->d.allele[0],v->d.allele[1],type)>=0);
        for(int j=0;j<5;j++){
            double *x=z[j],n=x[N],ac=x[AC];
            val(&s,n,1); val(&s,n,size[j]); val(&s,size[j]-n,size[j]);
            val(&s,x[HET],n); val(&s,x[DP],n); val(&s,x[GQ],n);
            val(&s,ac,1); val(&s,ac,2*n); val(&s,fmin(ac,2*n-ac),2*n);
            val(&s,x[NA],1); val(&s,x[R],x[NA]); val(&s,x[AA],x[AR]+x[AA]);
            for(int k=N16;k<=A20;k++) val(&s,x[k],1);
        }
        output(out,&s);
        if(++count%250000==0) fprintf(stderr,"%s %d records\n",argv[3],count);
    }
    OK(rc==-1 && bgzf_close(out)==0 && bcf_close(f)==0);
    fprintf(stderr,"%s finished: %d records\n",argv[3],count);
    free(s.s);free(gt);free(dp);free(gq);free(ad);
    bcf_destroy(v);bcf_hdr_destroy(h);
    return 0;
}
