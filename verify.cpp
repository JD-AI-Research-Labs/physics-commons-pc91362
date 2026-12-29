// Canonical balanced label assignments for the six bases in dimension five.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
using namespace std;
using P = array<int,5>;
using RayMap = array<int,30>;
using Assignment = array<int,6>;
P inverse5{0,1,3,2,4};
int mod(int a) { return (a%5+5)%5; }
P permutations[120];
map<P,int> index_of;
int mul[120][120], inv[120];
void init() {
    P p{0,1,2,3,4};
    int j=0;
    do { permutations[j]=p; index_of[p]=j++; } while(next_permutation(p.begin(),p.end()));
    assert(j==120);
    for(int a=0;a<120;a++) for(int b=0;b<120;b++){
        for(int i=0;i<5;i++) p[i]=permutations[a][permutations[b][i]];
        mul[a][b]=index_of.at(p);
        if(mul[a][b]==0) inv[a]=b;
    }
}
// Block 0 is the computational basis, blocks m+1 are the five finite slopes.
int image(int gate,int b,int j) {
    if(!b) {
        if(gate==0) return mod(j+1);
        if(gate==3) return mod(2*j);
        if(gate==5) return 5+j;
        return j;
    }
    int m=b-1;
    auto finite=[](int a,int t){return 5*(1+mod(a))+mod(t);};
    switch(gate) {
        case 0: return finite(m,j-2*m);
        case 1: return finite(m,j+1);
        case 2: return finite(m+1,j);
        case 3: return finite(4*m,3*j);
        case 4: return finite(-m,-j);
        default: return m==0?mod(-j):finite(-4*inverse5[m],-3*inverse5[m]*j);
    }
}
struct Map {
    Assignment block, position;
};
vector<Map> group;
void make_group() {
    RayMap id;
    for(int i=0;i<30;i++) id[i]=i;
    set<RayMap> seen{id};
    vector<RayMap> queue{id};
    for(size_t h=0;h<queue.size();h++){
        auto g=queue[h];
        for(int k=0;k<6;k++){
            RayMap f;
            for(int i=0;i<30;i++) f[i]=g[image(k,i/5,i%5)];
            if(seen.insert(f).second) queue.push_back(f);
        }
        Map d;
        for(int b=0;b<6;b++){
            d.block[b]=g[5*b]/5;
            P p;
            for(int j=0;j<5;j++){
                assert(g[5*b+j]/5==d.block[b]);
                p[j]=g[5*b+j]%5;
            }
            d.position[b]=index_of.at(p);
        }
        group.push_back(d);
    }
    assert(group.size()==6000);
}
// table[a][b][p] indexes maps sending blocks 0 and 1 to a and b.
// p is the permutation of labels on b expressed in coordinates of a.
struct Entry {
    int least = 120;
    vector<int> ties;
};
Entry table[6][6][120];
void first_block() {
    for(int k=0;k<int(group.size());k++){
        const auto &g=group[k];
        for(int p=0;p<120;p++){
            Entry &e=table[g.block[0]][g.block[1]][p];
            int a=mul[inv[g.position[0]]][mul[p][g.position[1]]];
            if(a<e.least) {e.least=a; e.ties.clear();}
            if(a==e.least) e.ties.push_back(k);
        }
    }
}
Assignment x{};
long long reps=0, weight=0;
long long counts[120]{};
const Entry &lookup(int a,int b) {
    return table[a][b][mul[inv[x[a]]][x[b]]];
}

constexpr int prime=31, root=2;
using Linear=array<int,5>;
using Quadratic=array<int,15>;
int powers[5], inverse_mod[prime];
Linear entries[5][120][5][5];

void prepare(){
    powers[0]=1;
    for(int i=1;i<5;i++)powers[i]=powers[i-1]*root%prime;
    assert(root!=1&&powers[4]*root%prime==1);
    for(int i=1;i<prime;i++){
        for(int j=1;j<prime;j++) if(i*j%prime==1) inverse_mod[i]=j;
        assert(inverse_mod[i]);
    }
    Linear f{0,1,2,3,4};
    int number=0;
    do{
        for(int m=0;m<5;m++)for(int x=0;x<5;x++)for(int y=0;y<5;y++)
            for(int j=0;j<5;j++)
                entries[m][number][x][y][f[j]]=powers[mod((x-y)*(m*(x+y)+j))];
        number++;
    }while(next_permutation(f.begin(),f.end()));
    assert(number==120);
}
// Coefficients of ad-bc in the monomial order i <= j.
Quadratic minor_row(const Linear &a,const Linear &b,const Linear &c,const Linear &d){
    Quadratic q;
    int pos=0;
    for(int i=0;i<5;i++)for(int j=i;j<5;j++){
        int v=a[i]*d[j]-b[i]*c[j];
        if(i!=j)v+=a[j]*d[i]-b[j]*c[i];
        q[pos++]=v%prime;
    }
    return q;
}
int rank_test(const Assignment &labels){
    Linear matrix[5][5]{};
    for(int x=0;x<5;x++)for(int y=0;y<5;y++){
        if(x==y) matrix[x][x][x]=5;
        else for(int h=0;h<5;h++){
            int t=0;
            for(int m=0;m<5;m++)t+=entries[m][labels[m+1]][x][y][h];
            matrix[x][y][h]=t%prime;
        }
    }
    Quadratic basis[15]{};
    int rank=0;
    for(int i=0;i<5;i++)for(int k=i+1;k<5;k++)
    for(int j=0;j<5;j++)for(int l=j+1;l<5;l++){
        auto q=minor_row(matrix[i][j],matrix[i][l],matrix[k][j],matrix[k][l]);
        for(int h=0;h<15;h++){
            int a=q[h];
            if(a==0)continue;
            if(!basis[h][h]){
                int v=inverse_mod[(a+prime)%prime];
                for(int t=h;t<15;t++)basis[h][t]=(q[t]*v)%prime;
                if(++rank==15)return rank;
                break;
            }
            for(int t=h+1;t<15;t++)q[t]=(q[t]-a*basis[h][t])%prime;
        }
    }
    return rank;
}

// Compare all transforms tied for the smallest first permutation.
// Only the lexicographically least assignment in each orbit reaches the rank test.
void visit() {
    int stabilizer=0;
    for(int i=0;i<6;i++) for(int j=0;j<6;j++) if(i!=j){
        auto &e=lookup(i,j);
        if(e.least>x[1]) continue;
        assert(e.least==x[1]);
        for(int k:e.ties){
            const auto &g=group[k];
            int left=inv[mul[x[i]][g.position[0]]];
            bool equal=true;
            for(int t=2;t<6;t++){
                int a=mul[left][mul[x[g.block[t]]][g.position[t]]];
                if(a<x[t]) return;
                if(a>x[t]) {equal=false;break;}
            }
            stabilizer+=equal;
        }
    }
    assert(stabilizer>0 && group.size()%stabilizer==0);
    weight+=group.size()/stabilizer;
    reps++;
    counts[x[1]]++;
    if(rank_test(x)!=15){
        cerr<<"Deficient assignment";
        for(int p:x)cerr<<" "<<p;
        cerr<<"\n";
        exit(1);
    }
}
void generate(int n){
    if(n==6) {visit();return;}
    for(int p=0;p<120;p++){
        x[n]=p;
        bool skip=false;
        for(int i=0;i<n;i++) if(lookup(i,n).least<x[1]||lookup(n,i).least<x[1]){
            skip=true;break;
        }
        if(!skip) generate(n+1);
    }
}
int main(){
    ios::sync_with_stdio(false);
    init();make_group();first_block();prepare();
    generate(1);
    for(int i=0;i<120;i++)if(counts[i])cout<<"first "<<i<<" representatives "<<counts[i]<<"\n";
    cout<<"group "<<group.size()<<" representatives "<<reps<<" weight "<<weight<<"\n";
    assert(weight==120LL*120*120*120*120);
    assert(reps==4147602);
    cout<<"mod "<<prime<<" root "<<root<<" checked "<<reps<<" all rank 15\n";
}
