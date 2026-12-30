// Recompute both integer searches using only the printed boundary.
// All sets of positive IDs are bitsets. No forbidden-group data is read.
#include <array>
#include <bitset>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <unordered_map>
#include <algorithm>
#include <cassert>
using namespace std;
using Bits=bitset<75>;
using Weights=array<int,18>;
using Layout=array<int,6>;
int p[75],n[66],ceiling,budget;
Bits conflicts[75];
unordered_map<Bits,bool> cache;
vector<int> order;
map<Layout,int> layouts;
long long visits;
using Group=array<Bits,6>;
vector<Group> leaves;
template<class F> void each(int m,F f){
 while(m){int i=__builtin_ctz(m);f(i);m&=m-1;}
}
int score(int m,const Weights& w){
 int sum=0;each(m,[&](int i){sum+=w[i];});return sum;
}
// Fix the threshold first. For a requested allocation all positions in
// the union have positive weight, and no other weights are necessary.
bool search(const vector<int>& rows,int t,Weights l,Weights h,vector<Weights>* out=nullptr){
 int split;
 for(;;){
  bool changed=false;split=-1;int widest=0;
  for(int b:n){
   int room=t-1-score(b,l);
   if(room<0)return false;
   each(b,[&](int i){if(h[i]>l[i]+room){h[i]=l[i]+room;changed=true;}});
  }
  for(int a:rows){
   int excess=score(a,h)-t;
   if(excess<0)return false;
   each(a,[&](int i){if(l[i]<h[i]-excess){l[i]=h[i]-excess;changed=true;}});
   if(out || score(a,l)<t)each(a,[&](int i){
    if(h[i]-l[i]>widest){widest=h[i]-l[i];split=i;}
   });
  }
  if(!changed)break;
 }
 if(split<0){
  if(out)out->push_back(l);
  return true;
 }
 int mid=(l[split]+h[split])/2;
 auto upper=h;upper[split]=mid;
 bool a=search(rows,t,l,upper,out);
 if(a&&!out)return true;
 l[split]=mid+1;
 return search(rows,t,l,h,out)||a;
}
int support(Bits s){
 int v=0;for(int i=0;i<75;i++)if(s[i])v|=p[i];return v;
}
bool fits(Bits s){
 auto found=cache.find(s);if(found!=cache.end())return found->second;
 int m=support(s);vector<int> rows;
 for(int i=0;i<75;i++)if(s[i])rows.push_back(p[i]);
 for(int t=ceiling;t>=2;t--){
  Weights l{},h{};each(m,[&](int i){l[i]=1;h[i]=t-1;});
  if(search(rows,t,l,h))return cache[s]=true;
 }
 return cache[s]=false;
}
void assign(Group g, Bits left,array<Bits,6> avail,Layout supp,int cost){
 if(cost>budget)return;
 ++visits;
 if(left.none()){layouts[supp]++;leaves.push_back(g);return;}
 int select=-1,best=7;
 for(int i:order)if(left[i]){
  int choices=0;
  for(int j=0;j<6;j++)if(avail[j][i]){
   auto s=g[j];s.set(i);
   if(cost+__builtin_popcount(p[i]&~supp[j])<=budget && fits(s))choices++;
   else avail[j].reset(i);
  }
  if(!choices)return;
  if(choices<best){best=choices;select=i;}
  if(best==1)break;
 }
 left.reset(select);
 for(int j=0;j<6;j++)if(avail[j][select]){
  auto next=avail;next[j]&=~conflicts[select];
  auto h=g;h[j].set(select);auto v=supp;v[j]|=p[select];
  assign(h,left,next,v,cost+__builtin_popcount(p[select]&~supp[j]));
 }
}
using Entry=array<int,19>;
using Model=array<Entry,6>;
set<Model> models;
void expand(array<vector<Entry>,6>& options,Model& m,int j){
 if(j==6){models.insert(m);return;}
 for(auto& v:options[j]){m[j]=v;expand(options,m,j+1);}
}
int main(){
 for(int& a:p)cin>>a;
 for(int& b:n)cin>>b;
 assert(cin);
 for(int i=0;i<75;i++){
  order.push_back(i);
  for(int j=0;j<i;j++)for(int x:n)for(int y:n)
   if(((p[i]|p[j])&~(x|y))==0 && ((p[i]&p[j])&~(x&y))==0){
    conflicts[i].set(j);conflicts[j].set(i);
   }
  each(p[i],[&](int k){
   assert(any_of(n,n+66,[&](int b){return ((p[i]^(1<<k))&~b)==0;}));
  });
 }
 stable_sort(order.begin(),order.end(),[](int i,int j){return conflicts[i].count()>conflicts[j].count();});
 int anchors[]={6,26,30,63,73};
 for(int i=0;i<18;i++)assert(any_of(n,n+66,[&](int b){return b&(1<<i);}));
 for(int a:anchors)for(int b:anchors)assert(a==b||conflicts[a][b]);
 for(int t:{19,20}){
  ceiling=t;budget=t==19?108:63;cache.clear();leaves.clear();layouts.clear();visits=0;
  Group g{},allowed;Layout s{};Bits left;left.set();int cost=0;
  for(auto& a:allowed)a.set();
  for(int j=0;j<5;j++){
   int i=anchors[j];g[j].set(i);allowed[j]&=~conflicts[i];left.reset(i);
   s[j]=p[i];cost+=__builtin_popcount(p[i]);
  }
  assign(g,left,allowed,s,cost);
  cout<<"T="<<t<<" visits="<<visits<<" leaves="<<leaves.size()<<endl;
  for(auto& [key,count]:layouts){for(int x:key)cout<<x<<" ";cout<<" assignments="<<count<<endl;}
  if(t==19)assert(leaves.empty());
 }
 assert(layouts.size()==2);
 // Enumerate each feasible allocation separately, then deduplicate matrices.
 for(auto& g:leaves){
  array<vector<Entry>,6> options;
  for(int j=0;j<6;j++){
   vector<int> rows;for(int i=0;i<75;i++)if(g[j][i])rows.push_back(p[i]);
   for(int t=2;t<=20;t++){
    Weights l{},h{};each(support(g[j]),[&](int i){l[i]=1;h[i]=min(15,t-1);});
    vector<Weights> sol;search(rows,t,l,h,&sol);
    for(auto& w:sol){
     Entry e{};copy(w.begin(),w.end(),e.begin());e[18]=t;
     options[j].push_back(e);
    }
   }
  }
  Model m;expand(options,m,0);
 }
 map<int,int> freq;
 for(auto& m:models)freq[m[0][2]]++;
 cout<<"A="<<freq[1]<<" B="<<freq[0]<<" total="<<models.size()<<endl;
 map<pair<int,int>,set<Entry>> catalog;
 for(const auto& m:models)for(int j=0;j<6;j++)catalog[{m[0][2],j}].insert(m[j]);
 for(auto& [key,rows]:catalog)for(auto& e:rows){
  cout<<"VECTOR "<<key.first<<" "<<key.second;
  for(int x:e)cout<<" "<<x;
  cout<<"\n";
 }
 assert(freq[1]==313344&&freq[0]==7680&&models.size()==321024);
}
