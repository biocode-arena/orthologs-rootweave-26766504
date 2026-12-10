// RootWeave: bounded protein search and genome-aware ancestral grouping.
// All algorithms here are implemented in this source; no external bioinformatics tools.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <omp.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
using namespace std;
static const string AA="ARNDCQEGHILKMFPSTWYVX";
static const int B[21][21]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0,-1},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3,-1},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3,-1},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3,-1},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2,-1},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2,-1},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3,-1},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3,-1},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3,-1},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1,-1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2,-1},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1,-1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2,-1},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2,-1},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0,-1},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3,-1},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4,-1},
{-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}};
// Ten physicochemical residue classes, used only to propose alignments.
static const int RED[21]={0,1,2,2,3,2,2,4,5,6,6,1,6,7,8,9,9,7,7,6,-1};
struct Protein {string id; vector<uint8_t> s; int sp=0; int self=0; array<float,20> composition{},expectation{};};
struct Edge {int a,b; float score; int raw; int ca,cb;};
struct DSU {vector<int> p,n;DSU(int s):p(s),n(s,1){iota(p.begin(),p.end(),0);}int get(int a){while(a!=p[a]){p[a]=p[p[a]];a=p[a];}return a;}void join(int a,int b){a=get(a);b=get(b);if(a==b)return;if(n[a]<n[b]||(n[a]==n[b]&&a>b))swap(a,b);p[b]=a;n[a]+=n[b];}};
auto start_time=chrono::steady_clock::now();
void logmsg(const string& s){cerr<<"[RootWeave "<<fixed<<setprecision(2)<<chrono::duration<double>(chrono::steady_clock::now()-start_time).count()<<"s] "<<s<<'\n';}
vector<Protein> read_tar(const string& path,int &species){
 ifstream f(path,ios::binary);if(!f)throw runtime_error("Cannot open input archive");
 vector<Protein> p; array<int,256> encode;encode.fill(20);for(int i=0;i<20;i++){encode[(uint8_t)AA[i]]=i;encode[(uint8_t)tolower(AA[i])]=i;}encode['U']=encode['u']=4;encode['O']=encode['o']=11;
 char h[512];species=0;unordered_set<string> ids;
 while(f.read(h,512)){
  bool zero=true;for(char c:h)if(c){zero=false;break;}if(zero)break;
  string name(h,strnlen(h,100));uint64_t len=0;for(int i=124;i<136;i++)if(h[i]>='0'&&h[i]<='7')len=(len<<3)+(h[i]-'0');
  bool fasta=name.size()>=4&&name.substr(name.size()-4)==".faa"&&(h[156]=='0'||h[156]==0);
  if(!fasta){f.seekg((len+511)/512*512,ios::cur);continue;}
  if(len>size_t(1)<<36)throw runtime_error("Archive member too large");string data(len,'\0');f.read(data.data(),len);if(!f)throw runtime_error("Truncated archive");f.seekg((512-len%512)%512,ios::cur);
  Protein *cur=nullptr;size_t x=0;
  while(x<data.size()){
   size_t end=data.find('\n',x);if(end==string::npos)end=data.size();
   if(data[x]=='>'){
    size_t a=x+1;while(a<end&&isspace((unsigned char)data[a]))a++;size_t b=a;while(b<end&&!isspace((unsigned char)data[b]))b++;
    string id=data.substr(a,b-a);if(id.empty()||!ids.insert(id).second)throw runtime_error("Empty or duplicate protein ID");
    p.push_back(Protein());cur=&p.back();cur->id=id;cur->sp=species;
   }else if(cur){for(size_t j=x;j<end;j++){unsigned char c=data[j];if(isalpha(c)){int v=encode[c];cur->s.push_back(v);cur->self+=max(0,B[v][v]);}}}
   x=end+1;
  }species++;
 }
 for(auto&a:p){int known=0;for(auto r:a.s)if(r<20){a.composition[r]++;known++;}for(float&v:a.composition)v/=max(1,known);for(int j=0;j<20;j++)for(int i=0;i<20;i++)a.expectation[j]+=a.composition[i]*B[i][j];}
 return p;
}
struct Anchor {int t,qpos,tpos;};
struct Candidate {int t,diag,count;};
static const int shapes[2][5]={{0,1,2,3,4},{0,2,3,5,7}};
uint32_t seedkey(const vector<uint8_t>&s,int pos,int shape){
 const int *pattern=shapes[shape];int a=RED[s[pos+pattern[0]]],b=RED[s[pos+pattern[1]]],c=RED[s[pos+pattern[2]]],d=RED[s[pos+pattern[3]]],e=RED[s[pos+pattern[4]]];
 if((a|b|c|d|e)<0)return UINT32_MAX;
 if((int(a==b)+int(a==c)+int(a==d)+int(a==e)>=3)||(b==c&&b==d&&b==e))return UINT32_MAX;
 return shape*100000+a+10*b+100*c+1000*d+10000*e;
}
struct Aln {int raw=0,ca=0,cb=0;};

Aln align(const Protein&a,const Protein&b,int diag,int width){
 int n=a.s.size(),m=b.s.size();if(!n||!m)return {};
 vector<int> h(m+1,0),v(m+1,-1000000),stx(m+1),sty(m+1),vx(m+1),vy(m+1);
 iota(sty.begin(),sty.end(),0);int best=0,bsx=0,bsy=0,bex=0,bey=0;
 int prevhi=0;
 for(int i=1;i<=n;i++){
  int lo=max(1,i+diag-width),hi=min(m,i+diag+width);if(lo>hi)continue;
  if(hi>prevhi){h[hi]=0;v[hi]=-1000000;stx[hi]=i-1;sty[hi]=hi;}
  int olddiag=lo>1?h[lo-1]:0,dx=olddiag?stx[lo-1]:i-1,dy=olddiag?sty[lo-1]:lo-1;
  int left=0,lx=i,ly=lo-1,gap=-1000000,gx=i,gy=lo-1;
  const int *row=B[a.s[i-1]];
  for(int j=lo;j<=hi;j++){
   int old=h[j],ox=stx[j],oy=sty[j];
   if(old-11>=v[j]-1){v[j]=old-11;vx[j]=ox;vy[j]=oy;}else v[j]--;
   if(left-11>=gap-1){gap=left-11;gx=lx;gy=ly;}else gap--;
   int z=olddiag+row[b.s[j-1]],zx=olddiag?dx:i-1,zy=olddiag?dy:j-1;
   if(v[j]>z){z=v[j];zx=vx[j];zy=vy[j];}if(gap>z){z=gap;zx=gx;zy=gy;}if(z<=0){z=0;zx=i;zy=j;}
   h[j]=left=z;stx[j]=lx=zx;sty[j]=ly=zy;
   if(z>best){best=z;bsx=zx;bsy=zy;bex=i;bey=j;}
   olddiag=old;dx=ox;dy=oy;
  }prevhi=hi;
 }
 return {best,bex-bsx,bey-bsy};
}
int ungapped(const Protein&a,const Protein&b,int d){int i=max(0,-d),j=i+d,cur=0,best=0;for(;i<(int)a.s.size()&&j<(int)b.s.size();i++,j++){cur=max(0,cur+B[a.s[i]][b.s[j]]);best=max(best,cur);}return best;}


#ifdef __AVX2__
struct alignas(32) Vec8 {__m256i v;};
// Eight independent affine-gap alignments share a query. Shift each subject by
// its seed diagonal, then pack its substitution profile in SIMD lanes. A row's
// upper cell is slot r+1 in the previous row and its diagonal cell is slot r.
vector<Aln> align_batch(const Protein&q,const vector<Protein>&p,const vector<Candidate>&c,size_t begin,size_t count,int width){
 int n=q.s.size(),cols=n+2*width+2,band=2*width+1;vector<Aln> result(count);
 if(!n)return result;
 vector<Vec8> profile(size_t(21)*cols);
 alignas(32) int scores[8];
 for(int col=1;col<cols;col++){
  int t=col-width;int letter[8];
  for(int lane=0;lane<8;lane++){letter[lane]=-1;if(lane<(int)count){auto &x=c[begin+lane];int j=t+x.diag;if(j>=1&&j<=(int)p[x.t].s.size())letter[lane]=p[x.t].s[j-1];}}
  for(int aa=0;aa<21;aa++){for(int lane=0;lane<8;lane++)scores[lane]=letter[lane]>=0?B[aa][letter[lane]]:-100000;profile[size_t(aa)*cols+col].v=_mm256_load_si256((__m256i*)scores);}
 }
 const __m256i zero=_mm256_setzero_si256(),neg=_mm256_set1_epi32(-1000000),one=_mm256_set1_epi32(1),open=_mm256_set1_epi32(11);
 vector<Vec8> h(band+1),v(band+1),hx(band+1),hy(band+1),vx(band+1),vy(band+1);
 for(int k=0;k<=band;k++){h[k].v=zero;v[k].v=neg;hx[k].v=hy[k].v=vx[k].v=vy[k].v=zero;}
 __m256i best=zero,bsx=zero,bsy=zero,bex=zero,bey=zero;
 for(int i=1;i<=n;i++){
  __m256i left=zero,lx=zero,ly=zero,gap=neg,gx=zero,gy=zero;
  __m256i ip=_mm256_set1_epi32(i),im=_mm256_set1_epi32(i-1);
  const Vec8 *row=profile.data()+size_t(q.s[i-1])*cols+i;
  for(int r=0;r<band;r++){
   __m256i olddiag=h[r].v,dx=hx[r].v,dy=hy[r].v,up=h[r+1].v,ux=hx[r+1].v,uy=hy[r+1].v;
   __m256i extension=_mm256_sub_epi32(v[r+1].v,one),opening=_mm256_sub_epi32(up,open),choose=_mm256_cmpgt_epi32(extension,opening);
   __m256i vertical=_mm256_max_epi32(extension,opening),ex=_mm256_blendv_epi8(ux,vx[r+1].v,choose),ey=_mm256_blendv_epi8(uy,vy[r+1].v,choose);
   extension=_mm256_sub_epi32(gap,one);opening=_mm256_sub_epi32(left,open);choose=_mm256_cmpgt_epi32(extension,opening);
   gap=_mm256_max_epi32(extension,opening);gx=_mm256_blendv_epi8(lx,gx,choose);gy=_mm256_blendv_epi8(ly,gy,choose);
   __m256i tp=_mm256_set1_epi32(i-width+r),tm=_mm256_sub_epi32(tp,one);
   choose=_mm256_cmpgt_epi32(olddiag,zero);__m256i zx=_mm256_blendv_epi8(im,dx,choose),zy=_mm256_blendv_epi8(tm,dy,choose),z=_mm256_add_epi32(olddiag,row[r].v);
   choose=_mm256_cmpgt_epi32(vertical,z);z=_mm256_max_epi32(z,vertical);zx=_mm256_blendv_epi8(zx,ex,choose);zy=_mm256_blendv_epi8(zy,ey,choose);
   choose=_mm256_cmpgt_epi32(gap,z);z=_mm256_max_epi32(z,gap);zx=_mm256_blendv_epi8(zx,gx,choose);zy=_mm256_blendv_epi8(zy,gy,choose);
   choose=_mm256_cmpgt_epi32(z,zero);z=_mm256_max_epi32(z,zero);zx=_mm256_blendv_epi8(ip,zx,choose);zy=_mm256_blendv_epi8(tp,zy,choose);
   choose=_mm256_cmpgt_epi32(z,best);best=_mm256_max_epi32(best,z);bsx=_mm256_blendv_epi8(bsx,zx,choose);bsy=_mm256_blendv_epi8(bsy,zy,choose);bex=_mm256_blendv_epi8(bex,ip,choose);bey=_mm256_blendv_epi8(bey,tp,choose);
   h[r].v=left=z;hx[r].v=lx=zx;hy[r].v=ly=zy;v[r].v=vertical;vx[r].v=ex;vy[r].v=ey;
  }
 }
 alignas(32) int raw[8],ca[8],cb[8];_mm256_store_si256((__m256i*)raw,best);_mm256_store_si256((__m256i*)ca,_mm256_sub_epi32(bex,bsx));_mm256_store_si256((__m256i*)cb,_mm256_sub_epi32(bey,bsy));
 for(size_t lane=0;lane<count;lane++)result[lane]={raw[lane],ca[lane],cb[lane]};return result;
}
#endif

int seed_extension(const Protein&a,const Protein&b,int q,int t){
 int span=min({8,(int)a.s.size()-q,(int)b.s.size()-t}),base=0;for(int k=0;k<span;k++)base+=B[a.s[q+k]][b.s[t+k]];
 int left=0,sum=0;for(int k=1;k<=64&&q-k>=0&&t-k>=0;k++){sum+=B[a.s[q-k]][b.s[t-k]];left=max(left,sum);if(left-sum>20)break;}
 int right=0;sum=0;for(int k=span;k<span+64&&q+k<(int)a.s.size()&&t+k<(int)b.s.size();k++){sum+=B[a.s[q+k]][b.s[t+k]];right=max(right,sum);if(right-sum>20)break;}
 return base+left+right;
}
uint64_t mix64(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
struct Occ {uint32_t seq,pos;};
struct QSeed {uint32_t key,pos;};
vector<Edge> search(const vector<Protein>&p,int threads){
 const int N=p.size(),K=200000,postcap=384;vector<uint64_t> freq(K),seen(K);size_t residues=0;
 vector<int> representative(N);unordered_map<uint64_t,int> identical;int unique_count=0;
 for(int i=0;i<N;i++){uint64_t h=1469598103934665603ULL;int known=0;for(auto a:p[i].s){h=(h^a)*1099511628211ULL;known+=a<20;}representative[i]=i;
  if(known>=10&&known>=.9*p[i].s.size()){while(true){auto it=identical.find(h);if(it==identical.end()){identical.emplace(h,i);break;}if(p[i].s==p[it->second].s){representative[i]=it->second;break;}h=mix64(h);}}if(representative[i]==i)unique_count++;
 }
 identical.clear();logmsg("Searching "+to_string(unique_count)+" distinct sequences");
 for(int i=0;i<N;i++){if(representative[i]!=i)continue;auto&a=p[i];residues+=a.s.size();for(int shape=0;shape<2;shape++)for(int j=0;j+shapes[shape][4]<(int)a.s.size();j++){auto k=seedkey(a.s,j,shape);if(k!=UINT32_MAX)freq[k]++;}}
 vector<size_t> offsets(K+1);for(int k=0;k<K;k++)offsets[k+1]=offsets[k]+min<uint64_t>(postcap,freq[k]);vector<Occ> index(offsets[K]);
 for(int i=0;i<N;i++)if(representative[i]==i)for(int shape=0;shape<2;shape++)for(int j=0;j+shapes[shape][4]<(int)p[i].s.size();j++){
  uint32_t k=seedkey(p[i].s,j,shape);if(k==UINT32_MAX)continue;uint64_t z=seen[k]++,cap=min<uint64_t>(postcap,freq[k]);
  uint64_t before=z*cap/freq[k],after=(z+1)*cap/freq[k];if(after>before)index[offsets[k]+before]={(uint32_t)i,(uint32_t)j};
 }
 vector<uint64_t>().swap(seen);logmsg("Indexed "+to_string(index.size())+" seed positions (bounded postings)");
 vector<vector<Edge>> perthread(threads);atomic<long long> nalign(0),ncandidate(0);
 #pragma omp parallel num_threads(threads)
 {
  auto &edges=perthread[omp_get_thread_num()];long long local_alignments=0,local_candidates=0;vector<Anchor> hits;vector<Candidate> cand,selected;vector<QSeed> seeds;
  #pragma omp for schedule(dynamic,1)
  for(int i=0;i<N;i++){
   if(representative[i]!=i)continue;
   hits.clear();cand.clear();seeds.clear();selected.clear();
   for(int shape=0;shape<2;shape++)for(int j=0;j+shapes[shape][4]<(int)p[i].s.size();j++){
    uint32_t k=seedkey(p[i].s,j,shape);if(k!=UINT32_MAX)seeds.push_back({k,(uint32_t)j});
   }
   size_t expected=0;for(auto&s:seeds)expected+=offsets[s.key+1]-offsets[s.key];
   const size_t budget=65536;
   if(expected>budget)sort(seeds.begin(),seeds.end(),[&](auto&a,auto&b){if(freq[a.key]!=freq[b.key])return freq[a.key]<freq[b.key];auto ha=mix64((uint64_t(a.key)<<32)|a.pos),hb=mix64((uint64_t(b.key)<<32)|b.pos);return ha<hb;});
   size_t used=0;
   for(auto&q:seeds){
    if(used>=budget)break;size_t begin=offsets[q.key],end=offsets[q.key+1];used+=end-begin;
    for(size_t x=begin;x<end;x++){auto &s=index[x];if(s.seq==(uint32_t)i)continue;hits.push_back({(int)s.seq,(int)q.pos,(int)s.pos});}
   }
   sort(hits.begin(),hits.end(),[](const Anchor&a,const Anchor&b){if(a.t!=b.t)return a.t<b.t;int da=(a.tpos-a.qpos+1000000)/8,db=(b.tpos-b.qpos+1000000)/8;if(da!=db)return da<db;return a.qpos<b.qpos;});
   for(size_t l=0;l<hits.size();){size_t r=l;int t=hits[l].t;while(r<hits.size()&&hits[r].t==t)r++;
    int bcnt=0,bd=0;size_t anchor=l;for(size_t x=l;x<r;){size_t y=x+1;int d=(hits[x].tpos-hits[x].qpos+1000000)/8;while(y<r&&(hits[y].tpos-hits[y].qpos+1000000)/8<=d+1)y++;
     int cnt=y-x;if(cnt>bcnt){bcnt=cnt;anchor=(x+y)/2;bd=hits[anchor].tpos-hits[anchor].qpos;}while(x<r&&(hits[x].tpos-hits[x].qpos+1000000)/8==d)x++;
    }
    if(bcnt<4){int best_extension=seed_extension(p[i],p[t],hits[anchor].qpos,hits[anchor].tpos);for(size_t z=l;z<r&&z<l+3;z++)if(z!=anchor){int extension=seed_extension(p[i],p[t],hits[z].qpos,hits[z].tpos);if(extension>best_extension){best_extension=extension;bd=hits[z].tpos-hits[z].qpos;}}if(best_extension>=32)bcnt=max(bcnt,best_extension/8);else bcnt=0;}
    if(bcnt>=2)cand.push_back({t,bd,bcnt});l=r;
   }
   sort(cand.begin(),cand.end(),[&](auto&a,auto&b){double va=a.count/sqrt(double(max<size_t>(1,p[a.t].s.size()))),vb=b.count/sqrt(double(max<size_t>(1,p[b.t].s.size())));if(va!=vb)return va>vb;return a.t<b.t;});
   unordered_map<int,int> spcount;vector<Candidate> diverse;
   for(auto&c:cand){int sp=p[c.t].sp;int n=spcount[sp]++;if(n>=4)continue;
    if(selected.size()<48)selected.push_back(c);else diverse.push_back(c);
   }
   sort(diverse.begin(),diverse.end(),[&](auto&a,auto&b){uint64_t ha=mix64(uint64_t(p[a.t].sp)*0x9e3779b9ULL+p[i].sp),hb=mix64(uint64_t(p[b.t].sp)*0x9e3779b9ULL+p[i].sp);if(ha!=hb)return ha<hb;return a.count==b.count?a.t<b.t:a.count>b.count;});
   unordered_map<int,int> extra;for(auto&c:diverse){if(extra[p[c.t].sp]++>=2)continue;selected.push_back(c);if(selected.size()>=96)break;}
   local_candidates+=selected.size();

   vector<Candidate> narrow,wide;
   for(auto&c:selected){int u=ungapped(p[i],p[c.t],c.diag);if(u<35)continue;local_alignments++;float denom=sqrt(double(max(1,p[i].self))*max(1,p[c.t].self));if(u/denom>.65)narrow.push_back(c);else wide.push_back(c);}
   for(int mode=0;mode<2;mode++){
    auto &todo=mode?wide:narrow;int width=mode?min(192,max(80,int(p[i].s.size()/8))):32;
    for(size_t begin=0;begin<todo.size();begin+=8){size_t count=min<size_t>(8,todo.size()-begin);vector<Aln> results;
#ifdef __AVX2__
     if(count>=3&&!getenv("ROOTWEAVE_SCALAR"))results=align_batch(p[i],p,todo,begin,count,width);
#endif
     if(results.empty())for(size_t lane=0;lane<count;lane++){auto &c=todo[begin+lane];results.push_back(align(p[i],p[c.t],c.diag,width));}
     for(size_t lane=0;lane<count;lane++){auto &c=todo[begin+lane];Aln a=results[lane];
      float denom=sqrt(double(max(1,p[i].self))*max(1,p[c.t].self)),expected_score=0;for(int aa=0;aa<20;aa++)expected_score+=p[i].expectation[aa]*p[c.t].composition[aa];
      a.raw-=int(max(0.f,expected_score+.5f)*min(a.ca,a.cb));float s=a.raw/denom;
      int significant=max(50,int(ceil(log(.041*min(p[i].s.size(),p[c.t].s.size())*max<size_t>(1,residues)/.01)/.267)));
      float ca=float(a.ca)/max<size_t>(1,p[i].s.size()),cb=float(a.cb)/max<size_t>(1,p[c.t].s.size());
      if(a.raw>=significant&&s>=0.035&&(min(ca,cb)>=0.30 || max(ca,cb)>=0.70)){
       if(i<c.t)edges.push_back({i,c.t,s,a.raw,a.ca,a.cb});else edges.push_back({c.t,i,s,a.raw,a.cb,a.ca});
      }
     }
    }
   }
  }
  nalign+=local_alignments;ncandidate+=local_candidates;
 }
 size_t total=N-unique_count;for(auto&v:perthread)total+=v.size();vector<Edge> e;e.reserve(total);for(int i=0;i<N;i++)if(representative[i]!=i)e.push_back({representative[i],i,1.0f,p[i].self,(int)p[i].s.size(),(int)p[i].s.size()});for(auto&v:perthread){e.insert(e.end(),v.begin(),v.end());vector<Edge>().swap(v);}
 sort(e.begin(),e.end(),[](auto&a,auto&b){if(a.a!=b.a)return a.a<b.a;if(a.b!=b.b)return a.b<b.b;if(a.score!=b.score)return a.score>b.score;if(a.ca+a.cb!=b.ca+b.cb)return a.ca+a.cb>b.ca+b.cb;return a.ca>b.ca;});e.erase(unique(e.begin(),e.end(),[](auto&a,auto&b){return a.a==b.a&&a.b==b.b;}),e.end());
 logmsg("Candidates "+to_string(ncandidate.load())+", alignments "+to_string(nalign.load())+", homology edges "+to_string(e.size()));return e;
}

uint64_t specieskey(int a,int b){if(a>b)swap(a,b);return (uint64_t(uint32_t(a))<<32)|uint32_t(b);}
struct BestHit {float score=0;int id=-1;};
bool whole_edge(const vector<Protein>&p,const Edge&e){return e.ca>=.30*p[e.a].s.size()&&e.cb>=.30*p[e.b].s.size();}

// An independently written sparse diffusion partitioner. Rows hold transition
// probabilities. Squaring explores two-step paths; power 2 sharpens them.
vector<int> diffuse_component(const vector<vector<pair<int,float>>>&graph){
 int n=graph.size();vector<vector<pair<int,float>>> flow=graph,next(n);
 auto normalize=[](vector<pair<int,float>>&row,int cap){
  sort(row.begin(),row.end(),[](auto&a,auto&b){return a.second==b.second?a.first<b.first:a.second>b.second;});
  if(row.size()>size_t(cap))row.resize(cap);float sum=0;for(auto&x:row)sum+=x.second;
  if(sum>0)for(auto&x:row)x.second/=sum;sort(row.begin(),row.end());
 };
 for(int i=0;i<n;i++){float self=0;for(auto x:flow[i])self=max(self,x.second);flow[i].push_back({i,max(.01f,self)});normalize(flow[i],96);}
 vector<float> acc(n);vector<int> touched;vector<int> previous(n,-1);int stable=0;
 for(int iteration=0;iteration<35;iteration++){
  int changed=0;
  for(int i=0;i<n;i++){
   touched.clear();auto &out=next[i];out.clear();
   for(auto a:flow[i])for(auto b:flow[a.first]){float &v=acc[b.first];if(v==0)touched.push_back(b.first);v+=a.second*b.second;}
   for(int j:touched){float v=acc[j];if(v>1e-7f)out.push_back({j,v*v});acc[j]=0;}
   normalize(out,64);int label=i;float best=-1;for(auto a:out)if(a.second>best){best=a.second;label=a.first;}
   if(label!=previous[i])changed++;previous[i]=label;
  }
  flow.swap(next);if(changed==0)stable++;else stable=0;if(stable>=5&&iteration>=10)break;
 }
 DSU d(n);for(int i=0;i<n;i++){int label=i;float best=-1;for(auto x:flow[i])if(x.second>best){best=x.second;label=x.first;}d.join(i,label);}
 vector<int> labels(n);for(int i=0;i<n;i++)labels[i]=d.get(i);return labels;
}
vector<int> cluster(const vector<Protein>&p,const vector<Edge>&e,int S){
 int N=p.size();vector<unordered_map<int,BestHit>> best(N);
 for(auto&x:e)if(whole_edge(p,x)&&p[x.a].sp!=p[x.b].sp){
  auto &a=best[x.a][p[x.b].sp],&b=best[x.b][p[x.a].sp];
  if(x.score>a.score||(x.score==a.score&&x.b<a.id))a={x.score,x.b};if(x.score>b.score||(x.score==b.score&&x.a<b.id))b={x.score,x.a};
 }
 vector<float> cutoff(N,1);unordered_map<uint64_t,vector<float>> samples;unordered_map<uint64_t,uint64_t> sample_count;
 for(auto&x:e)if(whole_edge(p,x)&&p[x.a].sp!=p[x.b].sp){float a=best[x.a][p[x.b].sp].score,b=best[x.b][p[x.a].sp].score;
  if(x.score>=0.99*max(a,b)){cutoff[x.a]=min(cutoff[x.a],x.score);cutoff[x.b]=min(cutoff[x.b],x.score);uint64_t key=specieskey(p[x.a].sp,p[x.b].sp),count=++sample_count[key];auto &v=samples[key];if(v.size()<512)v.push_back(x.score);else {uint64_t slot=mix64(uint64_t(x.a)*N+x.b)%count;if(slot<512)v[slot]=x.score;}}
 }
 vector<int> genome_size(S);for(auto &x:p)genome_size[x.sp]++;
 unordered_map<uint64_t,float> cal;vector<float> distances;vector<vector<pair<int,float>>> species_graph(S);
 for(auto &kv:samples){auto&v=kv.second;size_t m=v.size()/2;nth_element(v.begin(),v.begin()+m,v.end());cal[kv.first]=v[m];float d=-log(max(.03f,min(1.f,v[m])));int sa=kv.first>>32,sb=uint32_t(kv.first);int required=max(4,min(32,int(.02*min(genome_size[sa],genome_size[sb]))));if(v.size()>=size_t(required)){distances.push_back(d);species_graph[sa].push_back({sb,max(.0001f,d)});species_graph[sb].push_back({sa,max(.0001f,d)});}}
 float rootspan=1;if(!distances.empty()){size_t ix=(distances.size()-1)*9/10;nth_element(distances.begin(),distances.begin()+ix,distances.end());rootspan=max(.02f,distances[ix]);}samples.clear();sample_count.clear();
 vector<vector<float>> landmarks;vector<float> nearest(S,numeric_limits<float>::infinity());vector<bool> chosen(S,false);int anchor=0;
 for(int k=0;k<min(16,S);k++){
  vector<float> dd(S,numeric_limits<float>::infinity());dd[anchor]=0;chosen[anchor]=true;priority_queue<pair<float,int>,vector<pair<float,int>>,greater<pair<float,int>>> q;q.push({0,anchor});
  while(!q.empty()){auto [v,i]=q.top();q.pop();if(v>dd[i])continue;for(auto [j,w]:species_graph[i])if(v+w<dd[j]){dd[j]=v+w;q.push({dd[j],j});}}
  for(int i=0;i<S;i++)nearest[i]=min(nearest[i],dd[i]);landmarks.push_back(move(dd));int next=-1;float far=-1;for(int i=0;i<S;i++)if(!chosen[i]&&(next<0||nearest[i]>far)){next=i;far=nearest[i];}if(next<0)break;anchor=next;
 }
 vector<float> landmark_distances;for(auto&row:landmarks)for(float v:row)if(isfinite(v)&&v>1e-3)landmark_distances.push_back(v);
 if(!landmark_distances.empty()){size_t ix=(landmark_distances.size()-1)*9/10;nth_element(landmark_distances.begin(),landmark_distances.begin()+ix,landmark_distances.end());rootspan=max(.02f,landmark_distances[ix]);}

 DSU species_components(S);for(int i=0;i<S;i++)for(auto [j,w]:species_graph[i])species_components.join(i,j);vector<int> species_component(S);for(int i=0;i<S;i++)species_component[i]=species_components.get(i);
 // The diameter in a landmark L-infinity metric is the greatest coordinate
 // range. Computing it this way is linear in the number of represented genomes.
 auto species_span=[&](const vector<int>&ss){
  if(ss.size()<2)return 0.f;for(int i:ss)if(species_component[i]!=species_component[ss.front()])return rootspan;
  float span=-1;for(auto&row:landmarks){float lo=numeric_limits<float>::infinity(),hi=-1;for(int i:ss)if(isfinite(row[i])){lo=min(lo,row[i]);hi=max(hi,row[i]);}if(hi>=0)span=max(span,hi-lo);}return span<0?rootspan:span;
 };
 DSU d(N);vector<int> core;
 for(int ix=0;ix<(int)e.size();ix++){auto &x=e[ix];if(!whole_edge(p,x))continue;bool same=p[x.a].sp==p[x.b].sp;float t=same?min(cutoff[x.a],cutoff[x.b]):max(best[x.a][p[x.b].sp].score,best[x.b][p[x.a].sp].score)*.90f;if(x.score>=t){d.join(x.a,x.b);core.push_back(ix);}}
 // Only components carrying duplicated copies across distant genomes require
 // a deep-paralog split. A single-copy component keeps its connectivity.
 vector<vector<int>> components(N),compedges(N);for(int i=0;i<N;i++)components[d.get(i)].push_back(i);for(int ix:core)compedges[d.get(e[ix].a)].push_back(ix);
 vector<int> needflow;for(int c=0;c<N;c++)if(components[c].size()>=6){unordered_map<int,int> counts;for(int i:components[c])counts[p[i].sp]++;vector<int> duplicate;for(auto kv:counts)if(kv.second>=2)duplicate.push_back(kv.first);bool broad=species_span(duplicate)>=rootspan*.7f;
  if(broad)needflow.push_back(c);
 }
 DSU identical(N);for(auto &x:e)if(x.score>=.99999f&&p[x.a].s==p[x.b].s)identical.join(x.a,x.b);vector<int> canonical(N);for(int i=0;i<N;i++)canonical[i]=identical.get(i);
 vector<int> newlabel(N);iota(newlabel.begin(),newlabel.end(),0);int splits=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:splits)
 for(size_t task=0;task<needflow.size();task++){

  int c=needflow[task];auto &mem=components[c];unordered_map<int,int> local;vector<int> distinct;
  for(int i:mem)if(!local.count(canonical[i])){local[canonical[i]]=distinct.size();distinct.push_back(canonical[i]);}
  vector<vector<pair<int,float>>> graph(distinct.size());
  for(int ix:compedges[c]){auto &x=e[ix];int a=local[canonical[x.a]],b=local[canonical[x.b]];if(a==b)continue;float scale=1,confidence=1;
   if(p[x.a].sp!=p[x.b].sp){auto it=cal.find(specieskey(p[x.a].sp,p[x.b].sp));if(it!=cal.end())scale=max(.05f,it->second);confidence=x.score/max(best[x.a][p[x.b].sp].score,best[x.b][p[x.a].sp].score);}
   float w=x.score/scale;w*=confidence*confidence*confidence*confidence;graph[a].push_back({b,w});graph[b].push_back({a,w});
  }
  auto labels=diffuse_component(graph);unordered_set<int> unique;for(int i:mem){int label=labels[local[canonical[i]]];newlabel[i]=distinct[label];unique.insert(label);}splits+=max(0,(int)unique.size()-1);
 }
 if(!needflow.empty()){
  unordered_set<int> changed(needflow.begin(),needflow.end());DSU refined(N);
  for(int c=0;c<N;c++)if(!components[c].empty()){if(!changed.count(c)){for(int i:components[c])refined.join(i,c);}else {for(int i:components[c])refined.join(i,newlabel[i]);}}
  d=move(refined);
 }
 logmsg("Refined "+to_string(needflow.size())+" components into "+to_string(splits)+" additional branches");
 vector<vector<int>>().swap(components);vector<vector<int>>().swap(compedges);vector<int>().swap(core);
 int nmerged=0;
 for(int round=0;round<2;round++){
  vector<vector<int>> groups(N),spp(N);for(int i=0;i<N;i++)groups[d.get(i)].push_back(i);
  for(int i=0;i<N;i++)if(!groups[i].empty()){for(int j:groups[i])spp[i].push_back(p[j].sp);sort(spp[i].begin(),spp[i].end());spp[i].erase(unique(spp[i].begin(),spp[i].end()),spp[i].end());}
  struct Proposal {int a,b;float support;};vector<Proposal> proposals;
  for(int c=0;c<N;c++)if(!groups[c].empty()&&spp[c].size()<size_t(S)){
   auto &ss=spp[c];bool broad=species_span(ss)>rootspan*.70f;
   if(broad)continue;
   unordered_map<int,int> support;unordered_map<int,vector<int>> coverage;int total=0;
   for(int i:groups[c])for(auto &hit:best[i])if(!binary_search(ss.begin(),ss.end(),hit.first)&&hit.second.id>=0){int j=d.get(hit.second.id);support[j]++;coverage[j].push_back(hit.first);total++;}
   int dest=-1,num=0;for(auto&kv:support)if(kv.second>num||(kv.second==num&&kv.first<dest)){dest=kv.first;num=kv.second;}
   if(dest<0||dest==c||spp[dest].size()<=ss.size()||num<total*.70f)continue;
   auto &v=coverage[dest];sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());if(v.size()<size_t(min(2,S-(int)ss.size())))continue;
   proposals.push_back({c,dest,float(num)/total});
  }
  sort(proposals.begin(),proposals.end(),[](auto&a,auto&b){if(a.support!=b.support)return a.support>b.support;if(a.a!=b.a)return a.a<b.a;return a.b<b.b;});
  for(auto &q:proposals)if(d.get(q.a)!=d.get(q.b)){d.join(q.a,q.b);nmerged++;}
 }

 // A fragment component can attach to one larger component. Decisions are
 // made before joining anything, so partial alignments never act as bridges.
 vector<vector<int>> finalgroups(N);for(int i=0;i<N;i++)finalgroups[d.get(i)].push_back(i);
 vector<int> median_length(N),max_length(N);for(int c=0;c<N;c++)if(!finalgroups[c].empty()){vector<int> lens;for(int i:finalgroups[c])lens.push_back(p[i].s.size());max_length[c]=*max_element(lens.begin(),lens.end());nth_element(lens.begin(),lens.begin()+lens.size()/2,lens.end());median_length[c]=lens[lens.size()/2];}
 struct Partial {int source,dest,query;float score;};vector<Partial> partial;
 for(auto&x:e)for(int side=0;side<2;side++){int i=side?x.b:x.a,j=side?x.a:x.b,cover=side?x.cb:x.ca,a=d.get(i),b=d.get(j);
  if(a!=b&&max_length[a]<=.6*median_length[b]&&p[i].s.size()<=.6*p[j].s.size()&&cover>=.70*p[i].s.size()&&x.raw>=60&&x.raw>=.4*p[i].self)partial.push_back({a,b,i,float(x.raw)/max(1,p[i].self)});
 }
 sort(partial.begin(),partial.end(),[](auto&a,auto&b){if(a.source!=b.source)return a.source<b.source;if(a.dest!=b.dest)return a.dest<b.dest;if(a.query!=b.query)return a.query<b.query;return a.score>b.score;});
 vector<pair<int,int>> attachments;
 for(size_t left=0;left<partial.size();){size_t right=left;int a=partial[left].source;vector<pair<float,int>> rankings;
  while(right<partial.size()&&partial[right].source==a){int b=partial[right].dest;float sum=0,top=0;int count=0,last=-1;while(right<partial.size()&&partial[right].source==a&&partial[right].dest==b){auto &x=partial[right++];if(x.query!=last){last=x.query;sum+=x.score;top=max(top,x.score);count++;}}rankings.push_back({.7f*top+.3f*sum/max(1,count),b});}
  sort(rankings.begin(),rankings.end(),[](auto&a,auto&b){return a.first==b.first?a.second<b.second:a.first>b.first;});if(rankings.size()==1||rankings[0].first>=1.15f*rankings[1].first)attachments.push_back({a,rankings[0].second});left=right;
 }
 for(auto [a,b]:attachments)d.join(a,b);
 logmsg("Recovered "+to_string(nmerged)+" restricted duplicate branches");
 vector<int> g(N);for(int i=0;i<N;i++)g[i]=d.get(i);return g;
}
int main(int argc,char**argv){try{
 if(argc!=4)throw runtime_error("Expected archive, output, thread count");int threads=max(1,stoi(argv[3]));omp_set_num_threads(threads);int species;auto p=read_tar(argv[1],species);logmsg("Read "+to_string(p.size())+" proteins in "+to_string(species)+" genomes");vector<Edge> e;if(species>1)e=search(p,threads);
 if(const char*dump=getenv("ROOTWEAVE_DUMP")){ofstream f(dump);f<<setprecision(8);for(auto&x:e)f<<x.a<<'\t'<<x.b<<'\t'<<x.score<<'\t'<<x.raw<<'\t'<<x.ca<<'\t'<<x.cb<<'\n';ofstream m(string(dump)+".ids");for(auto&a:p)m<<a.id<<'\t'<<a.sp<<'\t'<<a.s.size()<<'\t'<<a.self<<'\n';}
 vector<int> g(p.size());if(species>1)g=cluster(p,e,species);else iota(g.begin(),g.end(),0);ofstream out(argv[2]);if(!out)throw runtime_error("Cannot open output");unordered_map<int,int> renumber;int n=0;for(int i=0;i<(int)p.size();i++){auto it=renumber.emplace(g[i],n);if(it.second)n++;out<<"RW"<<setw(8)<<setfill('0')<<it.first->second<<'\t'<<p[i].id<<'\n';}out.close();if(!out)throw runtime_error("Output write failed");logmsg("Wrote "+to_string(n)+" groups");return 0;
 }catch(const exception&e){cerr<<"RootWeave: "<<e.what()<<'\n';return 1;}}
