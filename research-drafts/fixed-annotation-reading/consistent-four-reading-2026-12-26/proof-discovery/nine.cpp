// Integer checker for the nine-page deficit. See Nine.md for the decomposition.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

using Three = array<int, 3>;
constexpr int matrices = 64*64*64;
constexpr int target = 14;
int d31[2][64], d22[16][16], d211[4][4][5][5], reorder[4][5];
int line[64][64][125], pairbits[matrices][3][3];
vector<Three> perms, sorted_columns;
vector<array<int, 2>> sorted_pairs;
int permuted_column[6][64];

void require(bool ok) {
    if (!ok) throw runtime_error("nine-page check failed");
}
int read(int limit) {
    int x;
    require(bool(cin >> x) && -limit <= x && x <= limit);
    return x;
}
Three digits(int x, int b) { return {x%b, x/b%b, x/b/b}; }
int pack(Three x, int b) { return x[0] + b*(x[1] + b*x[2]); }
Three permute(Three x, Three p) { return {x[p[0]], x[p[1]], x[p[2]]}; }
int relabel(int matrix, int rows, int cols) {
    Three x = permute(digits(matrix, 64), perms[cols]);
    for (int &a : x) a = permuted_column[rows][a];
    return pack(x, 64);
}
void setup() {
    for (auto &r : d31) for (auto &v : r) v = read(5);
    for (auto &r : d22) for (auto &v : r) v = read(5);
    for (auto &x : d211) for (auto &u : x)
        for (auto &r : u) for (auto &v : r) v = read(5);
    for (auto &r : reorder) {
        array<bool,5> seen = {};
        for (auto &v : r) {
            v = read(4);
            require(v>=0 && !seen[v]);
            seen[v] = true;
        }
    }
    for (int t=0; t<5; ++t) {
        int charge = 0;
        for (int i=0; i<3; ++i) {
            int j = reorder[i][t];
            charge += j==1 ? -2 : (j==2 || j==3);
        }
        require(charge==0 && reorder[3][reorder[3][t]]==t);
    }
    Three p = {0, 1, 2};
    do { perms.push_back(p); } while (next_permutation(p.begin(), p.end()));
    for (int i=0; i<5; ++i) for (int j=i; j<5; ++j) sorted_pairs.push_back({i,j});
    for (int x=0; x<64; ++x) {
        Three a = digits(x, 4);
        if (is_sorted(a.begin(), a.end())) sorted_columns.push_back(a);
        for (int i=0; i<6; ++i) permuted_column[i][x] = pack(permute(a, perms[i]), 4);
        for (int u=0; u<64; ++u) for (int t=0; t<125; ++t) {
            Three b = digits(u, 4), r = digits(t, 5);
            for (int i=0; i<3; ++i)
                line[x][u][t] += d211[a[i]][b[i]][r[(i+1)%3]][r[(i+2)%3]];
        }
    }
    sort(sorted_columns.begin(), sorted_columns.end());
    for (int x=0; x<matrices; ++x) {
        Three cols = digits(x, 64);
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            int &p = pairbits[x][i][j];
            for (int k=0; k<3; ++k) if (k!=j) p = 4*p + digits(cols[k],4)[i];
        }
    }
}
int two_pairs(int x, int y) {
    int sum = 0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j)
        sum += d22[pairbits[x][i][j]][pairbits[y][j][i]];
    return sum;
}

// Costs for a line through a repeated part, with two external pages.
// The role is 0 for A in AB|C, 1 for A in AC|B, 2 for C in CA|B.
// When all monochromatic masks agree there is just one role.
int weights[3][80], supplement[1024001];
int cost[3][125][64][64], low[3][125][64];
int potential(int z, Three a, Three t) {
    Three b = a;
    sort(b.begin(), b.end());
    int k = lower_bound(sorted_columns.begin(), sorted_columns.end(), b) - sorted_columns.begin();
    int value = weights[z][k];
    for (int i=0; i<3; ++i) {
        auto p = minmax(t[(i+1)%3], t[(i+2)%3]);
        array<int,2> key = {p.first, p.second};
        int j = lower_bound(sorted_pairs.begin(), sorted_pairs.end(), key) - sorted_pairs.begin();
        value += weights[z][20 + 4*j + a[i]];
    }
    return value;
}
int line_key(Three a, Three b, Three t) {
    Three q;
    for (int i=0; i<3; ++i) q[i] = 16*t[i] + 4*a[i] + b[i];
    sort(q.begin(), q.end());
    return pack(q, 80) + 1;
}
void prices(int w, int v) {
    int roles = w==v ? 1 : 3;
    for (int z=0; z<roles; ++z) for (auto &x : weights[z]) x = read(300);
    fill(begin(supplement), end(supplement), 0);
    int n = read(100);
    require(n>=0);
    for (int i=0; i<n; ++i) {
        int k = read(1024000);
        require(k>0);
        supplement[k] = read(300);
    }
    for (int z=0; z<roles; ++z) {
        int mono = z==2 ? v : w;
        int other = (w==v || z==2) ? z : 1-z;
        for (int t=0; t<125; ++t) {
            Three p = digits(t, 5), q = p;
            for (int &j : q) j = reorder[3][j];
            for (int u=0; u<64; ++u) {
                Three b = digits(u,4);
                int rebate = potential(other,b,q);
                low[z][t][u] = 1000000;
                for (int x=0; x<64; ++x) {
                    Three a = digits(x,4);
                    int r = line_key(a,b,p), s = line_key(b,a,q);
                    int h = potential(z,a,p) - rebate;
                    if (other==z) h += r<s ? supplement[r] : r>s ? -supplement[s] : 0;
                    else h += z==0 ? supplement[512000+r] : -supplement[512000+s];
                    int raw = d31[mono][x] + d31[mono][u] + 3*line[x][u][t];
                    cost[z][t][u][x] = 100*raw + h;
                    low[z][t][u] = min(low[z][t][u], cost[z][t][u][x]);
                }
            }
        }
    }
    // Check every cancellation used by the proof, including role reversal.
    for (int z=0; z<roles; ++z) for (int t=0; t<125; ++t) {
        int other = (w==v || z==2) ? z : 1-z;
        int mono = z==2 ? v : w;
        Three a = digits(t,5);
        for (auto &i : a) i = reorder[3][i];
        int s = pack(a,5);
        for (int x=0; x<64; ++x) for (int u=0; u<64; ++u) {
            require(line[x][u][t]==line[u][x][s]);
            int raw = d31[mono][x] + d31[mono][u] + 3*line[x][u][t];
            require(cost[z][t][u][x]+cost[other][s][x][u]==200*raw);
        }
    }
}

// A slice has two large parts and a singleton. For given rainbow columns
// and fixed singleton column u, the three other columns separate on each side.
int lower(int z, Three t, int u) {
    return low[z][t[0]][u] + low[z][t[1]][u] + low[z][t[2]][u];
}
int least(int z, Three t) {
    int m = 1000000;
    for (int u=0; u<64; ++u) m = min(m, lower(z,t,u));
    return m;
}
struct Option { int matrix, price; };
vector<Option> options(int z, Three t, int limit) {
    static int saving[matrices];
    vector<Option> out;
    for (int u=0; u<64; ++u) {
        int base = lower(z,t,u);
        if (base>limit) continue;
        auto extra = [&](int j, int x) { return cost[z][t[j]][u][x]-low[z][t[j]][u]; };
        for (int a=0; a<64; ++a) {
            int h = base + extra(0,a);
            if (h>limit) continue;
            for (int b=0; b<64; ++b) {
                int k = h + extra(1,b);
                if (k>limit) continue;
                for (int c=0; c<64; ++c) {
                    int d = k + extra(2,c);
                    if (d>limit) continue;
                    int x = pack({a,b,c},64);
                    if (!saving[x]) out.push_back({x,0});
                    saving[x] = max(saving[x], limit+1-d);
                }
            }
        }
    }
    for (auto &p : out) {
        p.price = limit+1-saving[p.matrix];
        saving[p.matrix] = 0;
    }
    sort(out.begin(),out.end(),[](Option a, Option b) { return a.price<b.price; });
    return out;
}
bool canonical(Three t) {
    for (Three p : perms) {
        Three q = t;
        for (int &j : q) j = pack(permute(digits(j,5),p),5);
        sort(q.begin(),q.end());
        if (q<t) return false;
    }
    return true;
}
struct State { int x, y, price, deficit; };
vector<State> states(int a, int b, int w, int v, int floor, int limit) {
    // Include all rows that could refute the stated floor.
    limit = max(limit, floor-1);
    map<pair<int,int>,int> best;
    for (int i=0; i<125; ++i) for (int j=i; j<125; ++j) for (int k=j; k<125; ++k) {
        Three t = {i,j,k}, s;
        if (!canonical(t)) continue;
        for (int r=0; r<3; ++r) {
            Three p;
            for (int h=0; h<3; ++h) p[h] = reorder[1][digits(t[h],5)[r]];
            s[r] = pack(p,5);
        }
        int l = least(a,t), m = least(b,s);
        if (l+m>limit) continue;
        auto left = options(a,t,limit-m), right = options(b,s,limit-l);
        for (auto [x,g] : left) for (auto [y,h] : right) {
            if (g+h>limit) break;
            int d = g+h + 200*two_pairs(x,y);
            require(d>=floor);
            if (d>limit) continue;
            pair<int,int> key = {x,y};
            for (int p=0; p<6; ++p) for (int q=0; q<6; ++q)
                key = min(key, make_pair(relabel(x,p,q),relabel(y,q,p)));
            auto it = best.emplace(key,d).first;
            it->second = min(it->second,d);
        }
    }
    vector<State> out;
    for (auto [key,d] : best) {
        auto [x,y] = key;
        int h = two_pairs(x,y);
        for (int r : digits(x,64)) h += d31[w][r];
        for (int r : digits(y,64)) h += d31[v][r];
        out.push_back({x,y,d,h});
    }
    sort(out.begin(),out.end(),[](State a, State b){ return a.price<b.price; });
    return out;
}

// Each rainbow mask omitting one part has label 1 in that part's order
// and 2 or 3 in each other order. These three charges add to zero.
constexpr int alpha[] = {0,10,15,20,25,30,40};
using Bounds = array<int,7>;
Bounds weighted[64][64];
void line_bounds() {
    for (int x=0; x<64; ++x) for (int u=0; u<64; ++u) {
        auto &m = weighted[x][u];
        m.fill(1000000);
        for (int t=0; t<125; ++t) {
            int h = 0;
            for (int j : digits(t,5)) h += j==1 ? -2 : (j==2 || j==3);
            for (int i=0; i<7; ++i) m[i] = min(m[i], 60*line[x][u][t] + alpha[i]*h);
        }
    }
}
array<Bounds,6> align(int x, int u) {
    array<Bounds,6> out = {};
    for (int p=0; p<6; ++p) for (int i : digits(x,64)) for (int j : digits(u,64))
        for (int k=0; k<7; ++k) out[p][k] += weighted[i][permuted_column[p][j]][k];
    return out;
}
using Triangle = array<int,6>;

// Distribute the conditional minima at each of the 27 rainbow cells
// among its three incident lines. Every complete assignment keeps its cost.
int redistribute(Triangle f, int budget) {
    constexpr int unit = 30000;
    int value[27][125], minimum[27], slack = unit*budget;
    auto init = [&](int id, int x, int y) {
        minimum[id] = 1000000;
        for (int t=0; t<125; ++t) {
            value[id][t] = unit*line[x][y][t];
            minimum[id] = min(minimum[id],value[id][t]);
        }
        slack -= minimum[id];
    };
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
        int k = 3*i+j;
        auto at = [&](int a,int b) { return digits(f[a],64)[b]; };
        init(k,    at(0,i),at(3,j));
        init(k+9,  at(1,i),at(5,j));
        init(k+18, at(2,i),at(4,j));
    }
    for (int pass=0; pass<3; ++pass) for (int r=0; r<27; ++r) {
        Three p = digits(r,3);
        Three id = {3*p[1]+p[2], 9+3*p[0]+p[2], 18+3*p[0]+p[1]};
        int m[3][5], charge[3][5];
        for (int j=0; j<3; ++j) {
            fill(m[j],m[j]+5,100000000);
            for (int t=0; t<125; ++t) {
                int s = digits(t,5)[p[j]];
                m[j][s] = min(m[j][s],value[id[j]][t]);
            }
            slack += minimum[id[j]];
            minimum[id[j]] = 100000000;
        }
        for (int t=0; t<5; ++t) {
            int total = 0;
            for (int j=0; j<3; ++j) total += m[j][reorder[j][t]];
            for (int j=0; j<3; ++j) {
                int pos = reorder[j][t], share = total/3 + (j==2 ? total%3 : 0);
                charge[j][pos] = share-m[j][pos];
                minimum[id[j]] = min(minimum[id[j]],share);
            }
        }
        for (int j=0; j<3; ++j) {
            slack -= minimum[id[j]];
            for (int t=0; t<125; ++t)
                value[id[j]][t] += charge[j][digits(t,5)[p[j]]];
        }
        if (slack<0) return pass;
    }
    throw runtime_error("unresolved triangle");
}
void check(int w, int v, int a, int b) {
    prices(w,v);
    constexpr int cap = 200*target;
    auto ab = states(0,0,w,w,a,cap-2*b);
    auto ca = w==v ? ab : states(2,1,v,w,b,cap-a-b);
    cout << "Mono " << w << w << v << "  floors " << a << ' ' << b
         << "  pair states " << ab.size() << ' ' << ca.size() << endl;
    long long triples = 0, passes[3] = {};
    for (auto l : ab) for (auto m : ca) for (auto n : ca) {
        if (l.price+m.price+n.price>cap) break;
        ++triples;
        int budget = target-l.deficit-m.deficit-n.deficit;
        if (budget<0) continue;
        auto A = align(l.x,m.y), B = align(l.y,n.y), C = align(m.x,n.x);
        set<Triangle> todo;
        for (int i=0; i<6; ++i) for (int j=0; j<6; ++j) for (int k=0; k<6; ++k) {
            int r=0;
            while (r<7 && A[i][r]+B[j][r]+C[k][r]<=60*budget) ++r;
            if (r==7) todo.insert({l.x,l.y,relabel(m.x,0,i),relabel(m.y,i,0),
                                   relabel(n.x,k,j),relabel(n.y,j,k)});
        }
        for (auto f : todo) ++passes[redistribute(f,budget)];
    }
    cout << "Triples " << triples << "  eliminated in each pass";
    for (auto x : passes) cout << ' ' << x;
    cout << endl;
}
int main() {
    setup();
    line_bounds();
    check(0,0,918,918);
    check(0,1,798,800);
    check(1,0,953,961);
    check(1,1,943,943);
    string extra;
    require(!(cin>>extra));
    cout << "Verified deficit at least " << target+1 << endl;
}
