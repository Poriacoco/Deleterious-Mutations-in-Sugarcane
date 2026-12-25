#define _POSIX_C_SOURCE 200809L
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <inttypes.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL %s:%d %s\n",__FILE__,__LINE__,#x);exit(1);}}while(0)
enum { RAW=390, NS=389, NP=4, GLOB=3, MAXROW=1859255 };
static const int size[]={237,49,103,389}, off[]={0,237,286,0};
static const char *gn[]={"Sh","So","Ss","All"};
static const char *types[]={"SNP","Indel","MNP","Other"};
static const char *cohort;
typedef struct {
    int pos,end,row,type,n[NP],poly;
    double mean[NP];
    unsigned info,decay;
    int step,prune;
    char *key;
    double *x;
} Marker;
static Marker *m;
static int nm;
static FILE *out(const char *name){
    FILE *f=fopen(name,"w");CHECK(f);return f;
}
static void bgline(BGZF *f,kstring_t *s){
    CHECK(kputc('\n',s)>=0);
    CHECK(bgzf_write(f,s->s,s->l)==(ssize_t)s->l);
    s->l=0;
}
static int ns_at(int size0,int pct){return (size0*pct+99)/100;}
static void reorder(bcf_hdr_t *h,const char *pop,int *order){
    FILE *f=fopen(pop,"r");CHECK(f);
    char buf[1024],id[512],group[128],extra;
    CHECK(fgets(buf,sizeof buf,f)&&!strcmp(buf,"IID\tGroup\n"));
    int seen[RAW]={0},n[3]={0};
    const int index[]={0,237,286};
    const char *label[]={"Cultivar","Officinarum","Wild"};
    FILE *map=out("order.tsv");fprintf(map,"IID\tGroup\tBCF_column\tLD_column\n");
    while(fgets(buf,sizeof buf,f)){
        CHECK(sscanf(buf,"%511s%127s %c",id,group,&extra)==2);
        int i=bcf_hdr_id2int(h,BCF_DT_SAMPLE,id),j=0;
        CHECK(i>=0 && i<RAW && !seen[i]);seen[i]=1;
        while(j<3 && strcmp(group,label[j]))j++;
        CHECK(j<3 && n[j]<size[j]);
        order[i]=index[j]+n[j]++;
        fprintf(map,"%s\t%s\t%d\t%d\n",id,group,i+1,order[i]+1);
    }
    for(int j=0;j<3;j++)CHECK(n[j]==size[j]);
    for(int i=0;i<RAW;i++)if(!seen[i]){
        CHECK(!strcmp(h->samples[i],"SRR21866402"));
        order[i]=-1;
    }
    CHECK(!ferror(f)&&!fclose(f)&&!fclose(map));
}
static int summarize(Marker *s,int j){
    double sum=0,lo=2,hi=-1;
    int n=0;
    for(int i=off[j];i<off[j]+size[j];i++){
        double x=s->x[i];if(x<0)continue;
        sum+=x;n++;if(x<lo)lo=x;if(x>hi)hi=x;
    }
    s->n[j]=n;s->mean[j]=n?sum/n:-1;
    if(hi>lo)s->info|=1u<<j;
    return n>=ns_at(size[j],80) && hi>lo && s->mean[j]>=.05-1e-12 && s->mean[j]<=.95+1e-12;
}
static void scan(const char *file,const char *pop,int snp){
    htsFile *f=bcf_open(file,"r");CHECK(f);
    CHECK(hts_set_threads(f,3)==0);
    bcf_hdr_t *h=bcf_hdr_read(f);CHECK(h && bcf_hdr_nsamples(h)==RAW);
    int order[RAW];reorder(h,pop,order);
    int ng=0,na=0,nd=0,rc=0,row=0,prev=0,step=0,fixed=0,raw[4]={0},kept[4]={0};
    int32_t *gt=NULL,*ad=NULL,*dp=NULL;
    bcf1_t *v=bcf_init();CHECK(v);
    m=calloc(MAXROW,sizeof(Marker));CHECK(m);
    FILE *keys=out("step.keys"),*sk=out("snp.keys"),*old=out("audit390.keys");
    int nold=0;
    BGZF *log=bgzf_open("markers.tsv.gz","w4");CHECK(log);
    kstring_t line={0,0,NULL},key={0,0,NULL};
    CHECK(kputs("CHROM\tPOS\tID\tREF\tALT\tEnd\tType\tStep01\tGTpoly\tPruneInput",&line)>=0);
    for(int j=0;j<4;j++)CHECK(ksprintf(&line,"\t%s_N\t%s_MeanALT\t%s_VarPositive\t%s",gn[j],gn[j],gn[j],j==3?"Shared3":j==0?"Sh_Decay":j==1?"So_Decay":"Ss_Decay")>=0);
    bgline(log,&line);
    while((rc=bcf_read(f,h,v))==0){
        row++;
        CHECK(row<=MAXROW && v->rid>=0 && !v->errcode && v->n_allele==2);
        CHECK(!strcmp(bcf_hdr_id2name(h,v->rid),"Chr08") && v->pos+1>=prev && v->pos+1<=62755067);
        CHECK(bcf_unpack(v,BCF_UN_STR)==0);
        int t=bcf_get_variant_types(v);
        int type=t==VCF_SNP?0:t==VCF_INDEL?1:t==VCF_MNP?2:3;
        CHECK(!snp||!type);raw[type]++;
        double x[NS];Marker a={.pos=(int)v->pos+1,.row=row,.type=type,.x=x};
        prev=a.pos;a.end=a.pos+(int)strlen(v->d.allele[0])-1;
        if(v->rlen>0 && v->rlen<=62755067 && a.pos+v->rlen-1>a.end)a.end=(int)(a.pos+v->rlen-1);
        CHECK(bcf_get_genotypes(h,v,&gt,&ng)==RAW*2);
        CHECK(bcf_get_format_int32(h,v,"DP",&dp,&nd)==RAW);
        int nad=bcf_get_format_int32(h,v,"AD",&ad,&na),ac=0;
        int oldn=0;double oldsum=0;
        for(int i=0;i<RAW;i++){
            int b=gt[2*i],c=gt[2*i+1];if(order[i]>=0)x[order[i]]=-1;
            if(b<0||c<0||bcf_gt_is_missing(b)||bcf_gt_is_missing(c))continue;
            CHECK(nad==RAW*2 && dp[i]>=8 && bcf_gt_allele(b)<=1 && bcf_gt_allele(c)<=1);
            int u=ad[2*i],w=ad[2*i+1];CHECK(u>=0 && w>=0 && (double)u+w>0);
            double r=w/((double)u+w);oldn++;oldsum+=r;
            if(order[i]<0)continue;
            x[order[i]]=r;ac+=bcf_gt_allele(b)+bcf_gt_allele(c);
        }
        summarize(&a,3);
        a.poly=ac>0&&ac<2*a.n[3];
        a.step=a.n[3]>=234&&a.mean[3]>=.05-1e-12&&a.mean[3]<=.95+1e-12;
        for(int j=0;j<3;j++)if(summarize(&a,j))a.decay|=1u<<j;
        a.prune=a.step && (a.info&8)!=0;
        if((a.decay&7)==7)a.decay|=8u;
        key.l=0;
        CHECK(ksprintf(&key,"Chr08\t%d\t%s\t%s\t%s",a.pos,v->d.id,v->d.allele[0],v->d.allele[1])>=0);
        if(oldn>=234&&oldsum/oldn>=.05-1e-12&&oldsum/oldn<=.95+1e-12){
            CHECK(fprintf(old,"%s\n",key.s)>0);nold++;
        }
        if(a.step){
            CHECK(fprintf(keys,"%s\n",key.s)>0);
            if(!type)CHECK(fprintf(sk,"%s\n",key.s)>0);
            step++;fixed+=!a.poly;kept[type]++;
        }
        if(!a.step&&!a.decay)continue;
        CHECK(ksprintf(&line,"%s\t%d\t%s\t%d\t%d\t%d",key.s,a.end,types[type],a.step,a.poly,a.prune)>=0);
        for(int j=0;j<4;j++){
            CHECK(ksprintf(&line,"\t%d\t",a.n[j])>=0);
            if(a.n[j])CHECK(ksprintf(&line,"%.10g",a.mean[j])>=0);else CHECK(kputs("NA",&line)>=0);
            CHECK(ksprintf(&line,"\t%d\t%d",(a.info>>j)&1,(a.decay>>j)&1)>=0);
        }
        bgline(log,&line);
        a.key=strdup(key.s);a.x=malloc(sizeof x);CHECK(a.key&&a.x);
        memcpy(a.x,x,sizeof x);m[nm++]=a;
    }
    {
        CHECK(rc==-1 && raw[0]==1530235 && nold==(snp?525178:644671));
        CHECK(row==(snp?1530235:1859255));
    }
    fprintf(stderr,"%s raw=%d union=%d step=%d fixed=%d\n",cohort,row,nm,step,fixed);
    FILE *counts=out("counts.tsv");
    fprintf(counts,"Type\tRaw\tStep01\tPruneInput\tSh\tSo\tSs\tShared3\n");
    for(int t=0;t<=4;t++){
        int totals[7]={0};
        for(int z=0;z<4;z++)if(t==4||z==t){totals[0]+=raw[z];totals[1]+=kept[z];}
        for(int i=0;i<nm;i++)if(t==4||m[i].type==t){
            totals[2]+=m[i].prune;
            for(int j=0;j<3;j++)totals[3+j]+=(m[i].decay>>j)&1;
            totals[6]+=(m[i].decay&7)==7;
        }
        fprintf(counts,"%s",t==4?"Total":types[t]);
        for(int i=0;i<7;i++)fprintf(counts,"\t%d",totals[i]);
        fprintf(counts,"\n");
    }
    CHECK(nm>0 && !fclose(counts)&&!fclose(keys)&&!fclose(sk)&&!fclose(old)&&!bgzf_close(log)&&!bcf_close(f));
    free(gt);free(ad);free(dp);free(key.s);free(line.s);bcf_destroy(v);bcf_hdr_destroy(h);
}

/* Complete-case Pearson correlation squared. Negative values signal failed checks. */
static inline double score(double sx,double sy,double xx,double yy,double xy,int n,int need){
    if(n<need)return -1;
    double a=n*xx-sx*sx,b=n*yy-sy*sy,c=n*xy-sx*sy;
    if(a<=1e-12*n*n||b<=1e-12*n*n)return -2;
    double r=c*c/(a*b);return r>1?1:r;
}
static inline double r2(int left,int right,int group,int *common){
    const double *x=m[left].x+off[group],*y=m[right].x+off[group];
    int n=0;double sx=0,sy=0,xx=0,yy=0,xy=0;
    #pragma omp simd reduction(+:n,sx,sy,xx,yy,xy)
    for(int k=0;k<size[group];k++){
        double u=x[k],v=y[k];int good=(u>=0)&(v>=0);
        u=good?u:0;v=good?v:0;
        n+=good;sx+=u;sy+=v;xx+=u*u;yy+=v*v;xy+=u*v;
    }
    *common=n;
    return score(sx,sy,xx,yy,xy,n,ns_at(size[group],group==3?50:70));
}
static uint64_t rnd(uint64_t *state){
    uint64_t x=(*state+=UINT64_C(0x9e3779b97f4a7c15));
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
static uint64_t below(uint64_t *state,uint64_t n){
    uint64_t r,limit=(-n)%n;do{r=rnd(state);}while(r<limit);
    return r%n;
}
static int cmp64(const void *a,const void *b){
    uint64_t x=*(const uint64_t*)a,y=*(const uint64_t*)b;return (x>y)-(x<y);
}
static int cmpd(const void *a,const void *b){
    double x=*(const double*)a,y=*(const double*)b;return (x>y)-(x<y);
}
static double quantile(double *v,int n,double p){
    double t=(n-1)*p;int k=(int)t;return k+1==n?v[k]:v[k]+(t-k)*(v[k+1]-v[k]);
}
/* Floyd sample of distinct pair ranks, sorted for sequential access. */
static uint64_t *sample(uint64_t total,int n,uint64_t seed){
    uint64_t *r=malloc((n+1)*sizeof(*r));CHECK(r);
    if(total==(uint64_t)n){for(int i=0;i<n;i++)r[i]=i;return r;}
    unsigned cap=1;while(cap<4u*n)cap*=2;
    uint64_t *h=calloc(cap,sizeof(*h));CHECK(h);
    for(int i=0;i<n;i++){
        uint64_t last=total-n+i,z=below(&seed,last+1);
        unsigned k=(z*2654435761u)&(cap-1);
        while(h[k]&&h[k]!=z+1)k=(k+1)&(cap-1);
        if(h[k]){
            z=last;k=(z*2654435761u)&(cap-1);
            while(h[k])k=(k+1)&(cap-1);
        }
        h[k]=z+1;r[i]=z;
    }
    free(h);qsort(r,n,sizeof(*r),cmp64);return r;
}
typedef struct {int n,*a;} Panel;
static Panel panel(int mode){
    Panel p={0,malloc(sizeof(int)*nm)};CHECK(p.a);
    for(int i=0;i<nm;i++)if(mode==4?m[i].prune:(int)((m[i].decay>>mode)&1))p.a[p.n++]=i;
    return p;
}
static int lb(Panel p,int pos){
    int lo=0,hi=p.n;
    while(lo<hi){int mid=(lo+hi)/2;if(m[p.a[mid]].pos<pos)lo=mid+1;else hi=mid;}
    return lo;
}
static const int edges[]={0,20,50,100,200,500,1000,2000,3000,5000,7500,10000,15000,20000,
                           30000,40000,50000,75000,100000,150000,200000,300000,500000,750000,1000000,5000000,10000000};
enum { NB=sizeof(edges)/sizeof(int)-1, CAP=50000, REP=10, EQ=5000 };
static double balanced(int a,int b,const int *idx){
    int n=0;double sx=0,sy=0,xx=0,yy=0,xy=0;
    for(int i=0;i<49;i++){
        double x=m[a].x[idx[i]],y=m[b].x[idx[i]];
        if(x<0||y<0)continue;
        n++;sx+=x;sy+=y;xx+=x*x;yy+=y*y;xy+=x*y;
    }
    return score(sx,sy,xx,yy,xy,n,35);
}
static void decay_bin(Panel p,int mode,int bin,int sub[3][REP][49],FILE *res,FILE *eq,FILE *audit){
    int lo=edges[bin],hi=edges[bin+1];
    uint64_t *prefix=calloc(p.n+1,sizeof(*prefix));int *start=malloc((p.n+1)*sizeof(int));
    CHECK(prefix&&start);
    int l=0,h=0;
    for(int i=0;i<p.n;i++){
        Marker *a=&m[p.a[i]];
        while(l<p.n&&m[p.a[l]].pos<=a->pos+lo)l++;
        while(h<p.n&&m[p.a[h]].pos<=a->pos+hi)h++;
        start[i]=l;
        if(l<h&&m[p.a[l]].pos<=a->end)start[i]=lb(p,a->end+1);
        prefix[i+1]=prefix[i]+(h>start[i]?h-start[i]:0);
    }
    uint64_t total=prefix[p.n],seed=UINT64_C(20261222)+1000*mode+bin;
    int take=total>CAP?CAP:(int)total;
    uint64_t *r=sample(total,take,seed);
    int *a=malloc((take+1)*sizeof(*a)),*b=malloc((take+1)*sizeof(*b));
    double *v=malloc((take+1)*sizeof(*v));CHECK(a&&b&&v);
    for(int k=0,i=0;k<take;k++){
        while(prefix[i+1]<=r[k])i++;
        a[k]=p.a[i];b[k]=p.a[start[i]+(int)(r[k]-prefix[i])];
        CHECK(m[a[k]].end<m[b[k]].pos&&m[b[k]].pos-m[a[k]].pos>lo&&m[b[k]].pos-m[a[k]].pos<=hi);
    }
    free(r);free(prefix);free(start);
    for(int j=0;j<3;j++)if(mode==j||mode==3){
        int valid=0,low=0,zero=0;
        double sx=0,sn=0,sd=0;
        for(int k=0;k<take;k++){
            int nc;double z=r2(a[k],b[k],j,&nc);
            if(k<3)fprintf(audit,"%s\t%s\t%d\t%d\t%d\t%d\t%.15g\n",mode==3?"shared":"own",gn[j],hi,m[a[k]].row,m[b[k]].row,nc,z);
            if(z<0){if(z==-1)low++;else zero++;continue;}
            v[valid++]=z;sx+=z;sn+=nc;sd+=m[b[k]].pos-m[a[k]].pos;
        }
        fprintf(res,"%s\t%s\t%d\t%d\t%d\t%"PRIu64"\t%d\t%d\t%d\t%d\t%"PRIu64,
            mode==3?"shared":"own",gn[j],p.n,lo,hi,total,take,valid,low,zero,seed);
        if(valid){
            qsort(v,valid,sizeof(*v),cmpd);
            fprintf(res,"\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\n",sd/valid,sn/valid,sx/valid,
                 quantile(v,valid,.5),quantile(v,valid,.05),quantile(v,valid,.95));
        }else fprintf(res,"\tNA\tNA\tNA\tNA\tNA\tNA\n");
        if(mode!=3)continue;
        int n=take<EQ?take:EQ;
        uint64_t *which=sample(take,n,seed+311111);
        for(int rep=0;rep<(j==1?1:REP);rep++){
            double sum=0;int count=0;
            for(int i=0;i<n;i++){
                int k=(int)which[i];
                double z=balanced(a[k],b[k],sub[j][rep]);
                if(z>=0){sum+=z;count++;}
            }
            fprintf(eq,"%s\t%d\t%d\t%d\t%d\t%d\t",gn[j],rep+1,lo,hi,n,count);
            if(count)fprintf(eq,"%.9g\n",sum/count);else fprintf(eq,"NA\n");
        }
        free(which);
    }
    free(a);free(b);free(v);
}
static void decay(void){
    FILE *res=out("decay.tsv"),*eq=out("balanced49.tsv"),*audit=out("audit_pairs.tsv");
    fprintf(res,"Panel\tGroup\tSites\tLoExclusive\tHiInclusive\tPairs\tDrawn\tValid\tLowN\tZeroVar\tSeed\tMeanBP\tMeanN\tMeanR2\tMedianR2\tP05\tP95\n");
    fprintf(eq,"Group\tRep\tLoExclusive\tHiInclusive\tDrawn\tValid\tMeanR2\n");
    fprintf(audit,"Panel\tGroup\tBinEnd\tRow1\tRow2\tN\tR2\n");
    int sub[3][REP][49];
    for(int j=0;j<3;j++)for(int rep=0;rep<REP;rep++){
        uint64_t *rows=sample(size[j],49,713001+j*100+rep);
        for(int k=0;k<49;k++)sub[j][rep][k]=off[j]+rows[k];
        free(rows);
    }
    for(int mode=0;mode<4;mode++){
        Panel p=panel(mode);
        for(int bin=0;bin<NB;bin++)decay_bin(p,mode,bin,sub,res,eq,audit);
        free(p.a);
    }
    CHECK(!fclose(res)&&!fclose(eq)&&!fclose(audit));
}

typedef struct {int idx,n,pos;double balance;} Candidate;
static int priority(const void *l,const void *r){
    const Candidate *a=l,*b=r;
    if(a->n!=b->n)return b->n-a->n;
    if(a->balance!=b->balance)return a->balance<b->balance?-1:1;
    if(a->pos!=b->pos)return a->pos-b->pos;
    return a->idx-b->idx;
}
typedef struct {
    int kept,block,why,n,ng,nvalid,attempt;
    double r;
} Decision;
static void prune(int mode){
    const char *names[]={"within100kb","pooled100kb","within200markers","Sh200markers","So200markers","Ss200markers"};
    const char *name=names[mode];
    int grp=mode>=3?mode-3:3;
    Panel p=panel(grp==3?4:grp);
    int radius=mode>=2?200:100000;
    double thr=mode>=2?.1:.2;
    Candidate *rank=malloc((p.n+1)*sizeof(Candidate));
    Decision *ans=calloc(p.n+1,sizeof(Decision));
    int *maxend=malloc((p.n+1)*sizeof(int));CHECK(rank&&ans&&maxend);
    int end=0;
    for(int i=0;i<p.n;i++){
        Marker *a=&m[p.a[i]];
        rank[i]=(Candidate){i,a->n[grp],a->pos,fabs(a->mean[grp]-.5)};
        if(a->end>end)end=a->end;
        maxend[i]=end;
    }
    qsort(rank,p.n,sizeof(Candidate),priority);
    int retained=0,over=0,ld=0,noinfo=0,noneval=0;
    uint64_t attempts=0,valid=0;
    for(int k=0;k<p.n;k++){
        int i=rank[k].idx,ii=p.a[i];
        Marker *a=&m[ii];Decision *d=&ans[i];d->block=-1;
        int lo=mode>=2?(i>radius?i-radius:0):lb(p,a->pos-radius);
        int hi=mode>=2?(i+radius+1<p.n?i+radius+1:p.n):lb(p,a->pos+radius+1);
        /* Reference spans take precedence, including long events beyond the LD radius. */
        int l=i;
        while(l>0&&maxend[l-1]>=a->pos)l--;
        for(int j=l;j<p.n&&m[p.a[j]].pos<=a->end;j++){
            if(ans[j].kept&&m[p.a[j]].end>=a->pos){d->block=j;d->why=1;over++;break;}
        }
        if(d->block>=0)continue;
        if((mode==0||mode==2)&&!(a->decay&7))noinfo++;
        for(int j=lo;j<hi&&d->block<0;j++){
            if(!ans[j].kept)continue;
            int jj=p.a[j];
            unsigned mask=mode==1?8u:mode>=3?(1u<<grp):(a->decay&m[jj].decay&7u);
            while(mask){
                int g=__builtin_ctz(mask);mask&=mask-1;
                int n;double val=r2(ii,jj,g,&n);
                d->attempt++;
                if(val<0)continue;
                d->nvalid++;
                if(val>thr){
                    d->why=2;d->block=j;d->ng=g;d->r=val;d->n=n;ld++;break;
                }
            }
        }
        attempts+=d->attempt;valid+=d->nvalid;
        if(d->block<0){
            d->kept=1;retained++;
            if(!d->nvalid)noneval++;
        }
    }
    char fn[128];
    snprintf(fn,sizeof fn,"%s.keys.tsv.gz",name);BGZF *keys=bgzf_open(fn,"w4");CHECK(keys);
    snprintf(fn,sizeof fn,"%s.decisions.tsv.gz",name);BGZF *log=bgzf_open(fn,"w4");CHECK(log);
    kstring_t line={0,0,NULL};
    CHECK(kputs("CHROM\tPOS\tID\tREF\tALT\tRow\tType\tDecision\tBlockRow\tBlockPos\tGroup\tN\tR2\tTried\tValid\tGroupMask",&line)>=0);
    bgline(log,&line);
    int last=0,kind[4]={0};
    for(int i=0;i<p.n;i++){
        Marker *a=&m[p.a[i]];Decision *d=&ans[i];
        if(d->kept){
            CHECK(a->pos>last);last=a->end;kind[a->type]++;
            CHECK(kputs(a->key,&line)>=0);bgline(keys,&line);
        }
        const char *why=d->kept?"keep":d->why==1?"overlap":"LD";
        CHECK(ksprintf(&line,"%s\t%d\t%s\t%s",a->key,a->row,types[a->type],why)>=0);
        if(d->kept)CHECK(kputs("\tNA\tNA",&line)>=0);
        else{
            Marker *b=&m[p.a[d->block]];CHECK(ans[d->block].kept);
            CHECK(ksprintf(&line,"\t%d\t%d",b->row,b->pos)>=0);
        }
        if(d->why==2)CHECK(ksprintf(&line,"\t%s\t%d\t%.15g",gn[d->ng],d->n,d->r)>=0);
        else CHECK(kputs("\tNA\tNA\tNA",&line)>=0);
        CHECK(ksprintf(&line,"\t%d\t%d\t%u",d->attempt,d->nvalid,a->decay&7u)>=0);
        bgline(log,&line);
    }
    CHECK(retained+over+ld==p.n && !bgzf_close(log)&&!bgzf_close(keys));
    snprintf(fn,sizeof fn,"%s.summary.tsv",name);FILE *f=out(fn);
    fprintf(f,"Dataset\tMode\tInput\tKept\tOverlap\tLD\tNoEligibleAfterOverlap\tKeptNoPriorTest\tTried\tValid\tSNP\tIndel\tMNP\tOther\n");
    fprintf(f,"%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%"PRIu64"\t%"PRIu64"\t%d\t%d\t%d\t%d\n",
        cohort,name,p.n,retained,over,ld,noinfo,noneval,attempts,valid,kind[0],kind[1],kind[2],kind[3]);
    CHECK(!fclose(f));
    fprintf(stderr,"%s %s input=%d retained=%d overlap=%d LD=%d\n",cohort,name,p.n,retained,over,ld);
    free(rank);free(ans);free(maxend);free(p.a);free(line.s);
}
int main(int argc,char **argv){
    CHECK(argc==4);
    cohort=argv[1];
    CHECK(!strcmp(cohort,"SNP")||!strcmp(cohort,"ALL"));
    scan(argv[2],argv[3],!strcmp(cohort,"SNP"));
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<7;i++){
        if(i==0)decay();else prune(i-1);
    }
    for(int i=0;i<nm;i++){free(m[i].x);free(m[i].key);}
    free(m);return 0;
}
