#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
#include <stdexcept>
#include <algorithm>

struct Sphere { double x,y,z,r; };
struct Grid {
    int n;
    double max_radius;
    std::vector<int> head, next;
    std::vector<Sphere> spheres;
    Grid(double limit):n(std::max(3,int(1/(2*limit)))),max_radius(limit),head(n*n*n,-1){}
    int wrap(int i) const {return (i+n)%n;}
    int index(int x,int y,int z) const {return (wrap(x)*n+wrap(y))*n+wrap(z);}
    void add(Sphere s){
        int cell=index(int(s.x*n),int(s.y*n),int(s.z*n));
        next.push_back(head[cell]); head[cell]=int(spheres.size()); spheres.push_back(s);
    }
    bool blocked(Sphere s) const {
        const int x=int(s.x*n),y=int(s.y*n),z=int(s.z*n);
        for(int i=x-1;i<=x+1;i++) for(int j=y-1;j<=y+1;j++) for(int k=z-1;k<=z+1;k++)
            for(int p=head[index(i,j,k)];p>=0;p=next[p]){
                const auto &b=spheres[p];
                double dx=s.x-b.x,dy=s.y-b.y,dz=s.z-b.z;
                dx-=std::nearbyint(dx);dy-=std::nearbyint(dy);dz-=std::nearbyint(dz);
                double d=s.r+b.r;
                if(dx*dx+dy*dy+dz*dz<d*d) return true;
            }
        return false;
    }
};
int main(int argc,char**argv){
    if(argc!=7 && argc!=8) return 2;
    std::ifstream input(argv[1]);
    std::vector<Sphere> coarse; Sphere s;
    while(input>>s.x>>s.y>>s.z>>s.r) coarse.push_back(s);
    if(coarse.size()!=32) return 3;
    double mean=0,limit=0;
    for(auto b:coarse){mean+=b.r/coarse.size();limit=std::max(limit,b.r);}
    const double rm=mean*600/3500, rf=mean*100/3500;
    std::array<Grid,3> grids={Grid(limit),Grid(rm*1.2),Grid(rf*1.2)};
    for(auto b:coarse) grids[0].add(b);
    std::mt19937_64 gen(std::stoull(argv[3]));
    std::uniform_real_distribution<double> uniform(0,1);
    for(int group=1;group<=2;group++){
        const double r=group==1?rm:rf;
        const int trials=group==1?std::stoi(argv[4]):std::stoi(argv[5]);
        const double cap=group==1?std::stod(argv[6]):(argc==8?std::stod(argv[7]):1);
        std::normal_distribution<double> normal(r,.05*r);
        double volume=0;
        for(int t=0;t<trials && volume<cap;t++){
            double radius;
            do{radius=normal(gen);}while(radius<.8*r||radius>1.2*r);
            Sphere a{uniform(gen),uniform(gen),uniform(gen),radius};
            bool ok=true;
            for(int g=0;g<=group;g++) if(grids[g].blocked(a)){ok=false;break;}
            if(ok){grids[group].add(a);volume+=4.1887902047863905*radius*radius*radius;}
        }
    }
    std::ofstream out(argv[2],std::ios::binary);
    for(int g=0;g<3;g++) {
        std::cout<<grids[g].spheres.size()<<" ";
        for(auto b:grids[g].spheres){double row[]={b.x,b.y,b.z,b.r};out.write(reinterpret_cast<char*>(row),sizeof(row));}
    }
    return out.good()?0:4;
}
