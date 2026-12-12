#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
using V=std::array<double,3>;
struct Ball{V x;double r;};
struct Pair{int i,j;};
double norm2(V v){return v[0]*v[0]+v[1]*v[1]+v[2]*v[2];}
V gap(V a,V b){V d;for(int k=0;k<3;k++){d[k]=a[k]-b[k];d[k]-=std::nearbyint(d[k]);}return d;}
int main(int argc,char**argv){
 if(argc!=6)return 2;
 std::ifstream in(argv[1],std::ios::binary);int n[3];in.read((char*)n,sizeof(n));
 int N=n[0]+n[1]+n[2];std::vector<Ball>b(N);in.read((char*)b.data(),sizeof(Ball)*N);if(!in)return 3;
 std::vector<Ball> initial=b,accepted=b;
 double solid=0;for(auto a:b)solid+=4.1887902047863905*std::pow(a.r,3);
 double low=solid,high=0,trial=std::stod(argv[5]);
 std::ofstream log(argv[2]);log<<"target,side,iterations,max_relative_overlap,p_over_E,accepted\n";log<<std::setprecision(12);
 int cap=std::stoi(argv[4]);
 while(true){
  b=accepted;double L=std::cbrt(solid/trial),skin=b.back().r/L;
  std::vector<double> r(N),hits(N);std::vector<V> dx(N),ref(N),velocity(N);
  std::vector<Pair> pairs; bool rebuild=true;double worst=0,pressure=0;int it=0;
  for(int i=0;i<N;i++)r[i]=b[i].r/L;
  for(;it<=cap;it++){
   if(rebuild){
    pairs.clear();int first=0;for(int g=0;g<3;g++){
     int end=first+n[g]; double maxr=*std::max_element(r.begin()+first,r.begin()+end);
     int m=std::max(1,int(1/(2*maxr+skin)));std::vector<int> head(m*m*m,-1),next(n[g]);
     auto ix=[m](int x,int y,int z){return (((x+m)%m*m+(y+m)%m)*m+(z+m)%m);};
     for(int i=first;i<end;i++){auto x=b[i].x;int c=ix(x[0]*m,x[1]*m,x[2]*m);next[i-first]=head[c];head[c]=i;}
     for(int i=first;i<N;i++){auto x=b[i].x;int a=x[0]*m,c=x[1]*m,d=x[2]*m;
      for(int u=-1;u<=std::min(1,m-2);u++)for(int v=-1;v<=std::min(1,m-2);v++)for(int w=-1;w<=std::min(1,m-2);w++)
       for(int j=head[ix(a+u,c+v,d+w)];j>=0;j=next[j-first]){
        if(j>=i)continue;double range=r[i]+r[j]+skin;if(norm2(gap(x,b[j].x))<range*range)pairs.push_back({i,j});}
     }first=end;
    }for(int i=0;i<N;i++)ref[i]=b[i].x;rebuild=false;
   }
   std::fill(dx.begin(),dx.end(),V{});std::fill(hits.begin(),hits.end(),0.);
   worst=0;pressure=0;
   for(auto pair:pairs){int i=pair.i,j=pair.j;V d=gap(b[i].x,b[j].x);double s=r[i]+r[j],q=norm2(d);
    if(q>=s*s)continue;double dist=std::sqrt(q),over=s-dist;worst=std::max(worst,over/s);
    pressure+=r[i]*r[j]/s*over*dist/3;
    double wi=r[j]*r[j]/(r[i]*r[i]+r[j]*r[j]);double mag=over/dist;
    for(int k=0;k<3;k++){dx[i][k]+=wi*mag*d[k];dx[j][k]-=(1-wi)*mag*d[k];}
    hits[i]+=wi;hits[j]+=1-wi;
   }
   if((worst<1e-4 && pressure<1e-8)||it==cap)break;
   for(int i=0;i<N;i++){
    double scale=.9/std::max(1.,hits[i]);for(int k=0;k<3;k++){auto &x=b[i].x[k];velocity[i][k]=.85*velocity[i][k]+scale*dx[i][k];x+=velocity[i][k];x-=std::floor(x);}
    if(norm2(gap(b[i].x,ref[i]))>=skin*skin*.249)rebuild=true;
   }
  }
  bool ok=worst<1e-4 && pressure<1e-8;
  log<<trial<<","<<L<<","<<it<<","<<worst<<","<<pressure<<","<<ok<<std::endl;
  if(ok){accepted=b;low=trial;}else high=trial;
  if((high && high-low<=.00012500001)||low>=.99)break;
  trial=high?(low+high)/2:low+.001;
 }
 double side=std::cbrt(solid/low);
 std::ofstream out(argv[3],std::ios::binary);out.write((char*)&side,sizeof(side));out.write((char*)accepted.data(),sizeof(Ball)*N);
 std::cout<<argv[3]<<" "<<solid<<" -> "<<low<<std::endl;
}
