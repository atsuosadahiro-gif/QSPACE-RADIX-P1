// Input: ceiling, weight cap, max offset, counts of maximal negatives and forbidden groups, 75 positive
// masks, negative masks, then each group as its length followed by IDs.
#include <array>
#include <vector>
#include <iostream>
using namespace std;
using Row=vector<int>;
using Box=array<int,19>;
vector<Row> pos,neg;
int T,cap,offset;
long long nodes=0;
Row readRow(){
 int mask;cin>>mask;
 Row r{18}; // last coordinate is the ceiling minus the variable threshold
 for(int i=0;i<18;i++)if(mask&(1<<i))r.push_back(i);
 return r;
}
bool possible(const Row& group, Box low, Box high){
 ++nodes;
 bool changed;
 int branch=-1;
 do{
  changed=false;
  int best=100;
  branch=-1;
  for(int id:group){
   const Row& r=pos[id];
   int top=0,bottom=0;
   for(int i:r){top+=high[i];bottom+=low[i];}
   if(top<T)return false;
   if(bottom>=T)continue;
   for(int i:r){
    int bound=T-top+high[i];
    if(bound>low[i]){low[i]=bound;changed=true;}
    int width=high[i]-low[i];
    if(width>0 && width<best){best=width;branch=i;}
   }
  }
  for(const Row& r:neg){
   int sum=0;
   for(int i:r)sum+=low[i];
   if(sum>=T)return false;
   for(int i:r){
    int bound=T-1-sum+low[i];
    if(bound<high[i]){high[i]=bound;changed=true;}
   }
  }
 }while(changed);
 if(branch<0)return true;
 int upper=high[branch];
 for(int x=low[branch];x<=upper;x++){
  high[branch]=low[branch]=x;
  if(possible(group,low,high))return true;
 }
 return false;
}
int main(){
 int n,g;cin>>T>>cap>>offset>>n>>g;
 for(int i=0;i<75;i++)pos.push_back(readRow());
 for(int i=0;i<n;i++)neg.push_back(readRow());
 Box low{},high;high.fill(cap);high[18]=offset;
 for(int k=0;k<g;k++){
  int size;cin>>size;
  Row ids(size);
  for(int& i:ids)cin>>i;
  if(!cin || possible(ids,low,high))return 1;
 }
 cout<<"UNSAT "<<g<<" groups, "<<nodes<<" nodes\n";
}
