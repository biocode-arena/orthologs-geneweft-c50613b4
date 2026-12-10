#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>
#include <cctype>
using namespace std;
struct Seq {string id; vector<unsigned char> s; vector<pair<int,int>> km; int genome; int self=0;};
struct Posting {int seq;};
struct Edge {int a,b; float score, cov;};
struct Aln {float score, cov;};
static const string AA="ARNDCQEGHILKMFPSTWYV";
static const int B[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
// Exchangeable residue groups define a compact 5-mer alphabet.
static const int RED[20]={0,1,2,3,4,2,3,5,6,7,7,1,7,8,9,10,10,11,8,7};
static const int KSIZE=248832; // 12^5
vector<Seq> readtar(const char *path){
 ifstream in(path,ios::binary); if(!in) throw runtime_error("cannot open tar"); vector<Seq> all; int genome=0; char h[512];
 while(in.read(h,512)){ if(h[0]==0) break; string sz(h+124, strnlen(h+124,12)); size_t len=strtoull(sz.c_str(),nullptr,8); string data(len,'\0'); in.read(data.data(),len); size_t pad=(512-len%512)%512; in.ignore(pad);
  if(h[156]!='0' && h[156]!='\0') continue;
  size_t p=0; Seq *cur=nullptr;
  while(p<data.size()){ size_t e=data.find('\n',p); if(e==string::npos)e=data.size(); if(e>p && data[p]=='>'){size_t z=p+1; while(z<e && !isspace((unsigned char)data[z]))z++; all.push_back(Seq{}); cur=&all.back(); cur->id=data.substr(p+1,z-p-1); cur->genome=genome;}
   else if(cur) for(size_t j=p;j<e;j++){char c=toupper((unsigned char)data[j]); auto k=AA.find(c); if(k!=string::npos){cur->s.push_back(k); cur->self+=B[k][k];} else if(isalpha((unsigned char)c)){cur->s.push_back(20); cur->self+=1;}}
   p=e+1; }
  genome++;
 } return all;
}
void makekm(Seq &x){ int code=0, valid=0; for(int p=0;p<(int)x.s.size();p++){int a=x.s[p]; if(a>=20){code=valid=0;continue;} code=(code*12+RED[a])%KSIZE; if(++valid>=5)x.km.emplace_back(code,p-4); } sort(x.km.begin(),x.km.end()); x.km.erase(unique(x.km.begin(),x.km.end(),[](auto a,auto b){return a.first==b.first;}),x.km.end()); }
Aln alignscore(const Seq &a,const Seq &b){
 int n=a.s.size(),m=b.s.size(); if(!n||!m)return {0,0};
 // Infer the dominant diagonal from matching reduced 5-mers.
 vector<int> bins((n+m)/32+4,0); vector<pair<int,int>> anchors; int off=m+1; size_t i=0,j=0; while(i<a.km.size()&&j<b.km.size()){
  if(a.km[i].first<b.km[j].first)i++; else if(a.km[i].first>b.km[j].first)j++; else {int idx=(a.km[i].second-b.km[j].second+off)/32; if(idx>=0&&idx<(int)bins.size())bins[idx]++; anchors.emplace_back(a.km[i].second,b.km[j].second); i++;j++;}}
 int peak=0,best=-1; for(int z=0;z<(int)bins.size();z++){int v=bins[z]+(z?bins[z-1]:0)+(z+1<(int)bins.size()?bins[z+1]:0); if(v>best){best=v;peak=z;}}
 if(best<2)return {0,0};
 int diag=peak*32+16-off, band=96+min(128,abs(n-m)/4);
 int minx=n,miny=m,maxx=0,maxy=0; for(auto [x,y]:anchors) if(abs((x-y)-diag)<=band){minx=min(minx,x);maxx=max(maxx,x);miny=min(miny,y);maxy=max(maxy,y);} float cov=anchors.empty()?0:min(1.0,min((double)(maxx-minx+45)/n,(double)(maxy-miny+45)/m));
 vector<int> prev(m+1,0), now(m+1,0), vert(m+1,-1000000); int top=0;
 int prevlo=1,prevhi=0;
 for(int x=1;x<=n;x++){
  int lo=max(1,x-diag-band),hi=min(m,x-diag+band); if(lo>hi){prevlo=1;prevhi=0;continue;}
  now[lo-1]=0; int horiz=-1000000;
  for(int y=lo;y<=hi;y++){
   int up=(y>=prevlo&&y<=prevhi)?prev[y]:0; int ul=(y-1>=prevlo&&y-1<=prevhi)?prev[y-1]:0;
   vert[y]=max(up-11, (y>=prevlo&&y<=prevhi?vert[y]:-1000000)-1); horiz=max(now[y-1]-11,horiz-1);
   int aa=a.s[x-1],bb=b.s[y-1], sub=(aa<20&&bb<20)?B[aa][bb]:-1;
   int v=max({0,ul+sub,vert[y],horiz}); now[y]=v; if(v>top)top=v;
  }
  swap(prev,now); prevlo=lo;prevhi=hi;
 }
 return {(float)(top/sqrt((double)max(1,a.self)*max(1,b.self))),cov};
}
struct DSU {vector<int> p; DSU(int n):p(n){iota(p.begin(),p.end(),0);} int root(int x){while(x!=p[x]){p[x]=p[p[x]];x=p[x];}return x;} void join(int x,int y){x=root(x);y=root(y);if(x!=y)p[y]=x;}};
int main(int argc,char**argv){try{
 if(argc!=4){cerr<<"usage: run.sh archive output threads\n";return 1;} int nt=max(1,atoi(argv[3])); vector<Seq> s=readtar(argv[1]); int n=s.size(); if(!n)throw runtime_error("no sequences");
 atomic<int> work{0}; auto parallel=[&](int count,auto fn){work=0; vector<thread> ts; for(int k=0;k<nt;k++) ts.emplace_back([&,k](){for(;;){int i=work.fetch_add(1);if(i>=count)break;fn(i,k);}});for(auto &t:ts)t.join();};
 parallel(n,[&](int i,int){makekm(s[i]);});
 vector<int> cnt(KSIZE,0); for(auto &x:s)for(auto q:x.km)cnt[q.first]++;
 vector<size_t> start(KSIZE+1,0); for(int k=0;k<KSIZE;k++)start[k+1]=start[k]+min(cnt[k],128);
 vector<Posting> post(start.back()); vector<int> fill(KSIZE,0); for(int i=0;i<n;i++)for(auto k:s[i].km){int h=k.first; if(fill[h]<128) post[start[h]+fill[h]++]={i};}
 vector<float> seedweight(KSIZE);for(int h=0;h<KSIZE;h++)seedweight[h]=1.0f/sqrtf((float)max(1,min(cnt[h],128)));
 // Per-worker counters are reused: initialization is linear in the number
 // of sequences, rather than repeated for every query.
 vector<vector<float>> counters(nt,vector<float>(n,0));
 vector<vector<pair<int,int>>> selected(n);
 parallel(n,[&](int i,int tid){ auto &counts=counters[tid]; vector<int> touched; for(auto k:s[i].km){int h=k.first; float w=seedweight[h]; for(size_t p=start[h];p<start[h+1];p++){int j=post[p].seq; if(j==i)continue; if(counts[j]==0)touched.push_back(j); counts[j]+=w;}}
  vector<pair<float,int>> cand; cand.reserve(touched.size()); for(int j:touched){if(counts[j]>=0.10){float v=counts[j]/sqrt((double)max<size_t>(1,s[i].km.size())*max<size_t>(1,s[j].km.size()));cand.emplace_back(v,j);} counts[j]=0;} auto order=[](auto a,auto b){return a.first!=b.first?a.first>b.first:a.second<b.second;}; if(cand.size()>1024){nth_element(cand.begin(),cand.begin()+1024,cand.end(),order);cand.resize(1024);} sort(cand.begin(),cand.end(),order);
  unordered_map<int,int> pergenome; int total=0, limit=n>50000?100:200, near=n>50000?45:60;
  for(auto [v,j]:cand){if(total>=limit)break; bool chosen=total<near || pergenome[s[j].genome]<2; if(!chosen)continue; pergenome[s[j].genome]++; total++; selected[i].emplace_back(min(i,j),max(i,j));}
 });
 vector<vector<float>>().swap(counters); vector<Posting>().swap(post);vector<int>().swap(cnt);vector<int>().swap(fill);vector<float>().swap(seedweight);vector<size_t>().swap(start);
 vector<pair<int,int>> pairs; size_t paircapacity=0;for(auto &v:selected)paircapacity+=v.size();pairs.reserve(paircapacity); for(auto &v:selected)pairs.insert(pairs.end(),v.begin(),v.end()); vector<vector<pair<int,int>>>().swap(selected);
 sort(pairs.begin(),pairs.end()); pairs.erase(unique(pairs.begin(),pairs.end()),pairs.end());
 vector<Aln> scores(pairs.size()); parallel((int)pairs.size(),[&](int i,int){scores[i]=alignscore(s[pairs[i].first],s[pairs[i].second]);});
 vector<Edge> es; es.reserve(min(pairs.size(),(size_t)n*16)); for(size_t i=0;i<pairs.size();i++)if(scores[i].score>=0.06f)es.push_back({pairs[i].first,pairs[i].second,scores[i].score,scores[i].cov});
 vector<pair<int,int>>().swap(pairs);vector<Aln>().swap(scores);for(auto &x:s)vector<pair<int,int>>().swap(x.km);
 vector<unordered_map<int,float>> genomebest(n); vector<float> crossbest(n,0); for(auto e:es){if(e.cov>=0.25f && s[e.a].genome!=s[e.b].genome){auto &a=genomebest[e.a][s[e.b].genome];a=max(a,e.score);auto &b=genomebest[e.b][s[e.a].genome];b=max(b,e.score);crossbest[e.a]=max(crossbest[e.a],e.score);crossbest[e.b]=max(crossbest[e.b],e.score);}}
 const float ratio=0.75f;
 DSU ds(n); for(auto e:es){if(e.cov<0.25f || e.score * sqrt((double)max(1,s[e.a].self)*max(1,s[e.b].self)) < 90)continue;bool keep=false; if(s[e.a].genome!=s[e.b].genome){float aa=genomebest[e.a][s[e.b].genome],bb=genomebest[e.b][s[e.a].genome];keep=e.score>=ratio*aa && e.score>=ratio*bb;}else{keep=e.score>=max(crossbest[e.a],crossbest[e.b])*0.95f && e.score>=0.22f;}
  if(keep)ds.join(e.a,e.b);}
 // Infer recent-duplication branches from nested genome sets. Genome
 // affinities use the mean best hit per protein and target genome.
 auto keypair=[](int a,int b)->uint64_t{if(a>b)swap(a,b);return (uint64_t)(uint32_t)a<<32|(uint32_t)b;};
 unordered_map<uint64_t,pair<double,int>> affinity;
 for(int i=0;i<n;i++) for(auto [g,v]:genomebest[i]){auto &z=affinity[keypair(s[i].genome,g)]; z.first+=v;z.second++;}
 vector<unordered_map<int,float>>().swap(genomebest);
 vector<vector<int>> memberspecies(n); for(int i=0;i<n;i++)memberspecies[ds.root(i)].push_back(s[i].genome);
 for(auto &v:memberspecies){sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());}
 struct Branch {int small,large; vector<float> support;};
 unordered_map<uint64_t,Branch> branch;
 for(auto e:es){ if(e.cov<0.25f || e.score<0.10f || e.score*sqrt((double)max(1,s[e.a].self)*max(1,s[e.b].self))<100)continue; int a=ds.root(e.a),b=ds.root(e.b); if(a==b)continue;
  int x=e.a,y=e.b; if(memberspecies[a].size()>memberspecies[b].size()){swap(a,b);swap(x,y);} auto &sa=memberspecies[a];auto &sb=memberspecies[b];
  if(sa.size()<2 || sa.size()>16 || sa.size()>=sb.size())continue;
  if(binary_search(sa.begin(),sa.end(),s[y].genome))continue;
  if(!all_of(sa.begin(),sa.end(),[&](int g){return binary_search(sb.begin(),sb.end(),g);}))continue;
  uint64_t key=keypair(a,b); auto it=branch.find(key); if(it==branch.end())it=branch.emplace(key,Branch{a,b,vector<float>(sa.size(),0)}).first;
  size_t idx=lower_bound(sa.begin(),sa.end(),s[x].genome)-sa.begin();it->second.support[idx]=max(it->second.support[idx],e.score);
 }
 vector<pair<float,pair<int,int>>> proposals;
 for(auto &kv:branch){auto &br=kv.second;auto &sa=memberspecies[br.small];auto &sb=memberspecies[br.large];
  if(*min_element(br.support.begin(),br.support.end())<0.10f)continue;
  double inside=1e9, outside=0; bool enough=true;
  for(size_t i=0;i<sa.size();i++) for(size_t j=0;j<i;j++){auto it=affinity.find(keypair(sa[i],sa[j]));if(it==affinity.end()||it->second.second<5){enough=false;continue;}inside=min(inside,it->second.first/it->second.second);}
  for(int a:sa)for(int b:sb)if(!binary_search(sa.begin(),sa.end(),b)){auto it=affinity.find(keypair(a,b));if(it==affinity.end()||it->second.second<5){enough=false;continue;}outside=max(outside,it->second.first/it->second.second);}
  if(enough && inside>outside+0.03){float mean=accumulate(br.support.begin(),br.support.end(),0.0f)/br.support.size();proposals.push_back({mean,{br.small,br.large}});}
 }
 sort(proposals.begin(),proposals.end(),[](auto a,auto b){return a.first!=b.first?a.first>b.first:a.second<b.second;});
 vector<char> branchused(n,0);for(auto p:proposals){int a=p.second.first,b=p.second.second;if(!branchused[a]){ds.join(b,a);branchused[a]=1;}}
 // Attach a short isolated fragment only when two genomes independently
 // support the same family and no competing family has a similar match.
 vector<int> rootsize(n,0);for(int i=0;i<n;i++)rootsize[ds.root(i)]++;
 struct FragmentHit {int fragment,group,genome;float score;}; vector<FragmentHit> fh;
 for(auto e:es){for(int flip=0;flip<2;flip++){int x=flip?e.b:e.a,y=flip?e.a:e.b;int rx=ds.root(x),ry=ds.root(y);if(rx==ry||rootsize[rx]!=1||rootsize[ry]<2||s[x].s.size()>120||s[y].s.size()<3*s[x].s.size())continue;
  float norm=e.score*sqrt((double)max(1,s[y].self)/max(1,s[x].self));if(norm>=0.30f)fh.push_back({x,ry,s[y].genome,norm});}}
 sort(fh.begin(),fh.end(),[](auto a,auto b){if(a.fragment!=b.fragment)return a.fragment<b.fragment;if(a.group!=b.group)return a.group<b.group;if(a.genome!=b.genome)return a.genome<b.genome;return a.score>b.score;});
 for(size_t i=0;i<fh.size();){size_t j=i;while(j<fh.size()&&fh[j].fragment==fh[i].fragment)j++;
  int bestgroup=-1;float bestrank=0,bestmax=0,competitor=0;vector<pair<int,float>> maxima;
  for(size_t k=i;k<j;){size_t end=k;while(end<j&&fh[end].group==fh[k].group)end++;
   float first=0,second=0;int lastgenome=-1;for(size_t z=k;z<end;z++)if(fh[z].genome!=lastgenome){lastgenome=fh[z].genome;float v=fh[z].score;if(v>first){second=first;first=v;}else if(v>second)second=v;}
   maxima.push_back({fh[k].group,first});if(second>=0.45f && first+second>bestrank){bestgroup=fh[k].group;bestrank=first+second;bestmax=first;}k=end;
  }
  for(auto [g,v]:maxima)if(g!=bestgroup)competitor=max(competitor,v);
  if(bestgroup>=0 && competitor<0.8f*bestmax)ds.join(bestgroup,fh[i].fragment);
  i=j;
 }
 vector<int> group(n); for(int i=0;i<n;i++)group[i]=ds.root(i);
 ofstream out(argv[2]);if(!out)throw runtime_error("cannot open output"); for(int i=0;i<n;i++)out<<"G"<<group[i]<<'\t'<<s[i].id<<'\n'; out.close();if(!out)throw runtime_error("output write failed"); cerr<<"GeneWeft: "<<n<<" proteins, "<<es.size()<<" retained pairs\n";return 0;
 }catch(const exception &e){cerr<<"GeneWeft: "<<e.what()<<'\n';return 1;}}
