// Windowed certification for Erdos problem 1210, C++17.
// Only unsigned 64-bit arithmetic enters the bound. Values in the
// difference buffer are residues modulo 2^64. See the accompanying proof.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using I = std::uint32_t;
constexpr U unit = U(1) << 59;
constexpr I maximum = 1000000000;
constexpr I chunk = 1u << 16;
constexpr I pieces = 8; // number of knots per octave, a power of two

void require(bool b, const char* message) {
    if (!b) throw std::runtime_error(message);
}

struct Knot {
    I d;   // left endpoint of a segment of the majorant
    U f;   // ordinate
    U s;   // forward difference, in Z / (2^64)
};

struct Envelope {
    std::vector<Knot> knots;
    // The last vertex is beyond the requested range.
    explicit Envelope(I n) {
        I d = 1, step = 1;
        for (;;) {
            if (d == 2*pieces*step) step *= 2;
            U denominator = U(d)*step;
            U f = (unit/denominator + (unit%denominator != 0))*step;
            if (!knots.empty()) {
                auto& prev = knots.back();
                I width = d-prev.d;
                require(prev.f%width == 0 && f%width == 0, "nonintegral slope");
                prev.s = f/width - prev.f/width;
            }
            knots.push_back({d, f, 0});
            if (d > n) break;
            d += step;
        }
    }

    std::size_t at(I d) const {
        return std::upper_bound(knots.begin(), knots.end(), d,
            [](I a, const Knot& k) { return a < k.d; })-knots.begin()-1;
    }

    U eval(I d) const {
        const auto& k = knots[at(d)];
        return k.f + (d-k.d)*k.s;
    }

    // Add f(n-t) to L <= n <= R and zero elsewhere, by updating
    // the second backward difference at the endpoints and interior knots.
    // Output pointer v is positioned at L, and has two spare cells past R.
    inline void window(U* v, I t, I L, I R) const {
        if (L>R) return;
        I a = L-t, b = R-t;
        std::size_t i = (a==1 ? 0 : at(a));
        U s = knots[i].s, h = knots[i].f+(a-knots[i].d)*s;
        v[0] += h;
        v[1] += s-h;
        while (knots[i+1].d < b) {
            ++i;
            v[knots[i].d-a+1] += knots[i].s-s;
            s = knots[i].s;
        }
        h = knots[i].f + (b-knots[i].d)*s;
        v[b-a+1] -= h+s;
        v[b-a+2] += h;
    }
};

std::vector<I> small_primes(I r) {
    std::vector<I> ps;
    std::vector<bool> composite(r+1);
    for (I p=2;p<=r;++p) {
        if (composite[p]) continue;
        ps.push_back(p);
        for (I j=p*p;j<=r;j+=p) composite[j]=true;
    }
    return ps;
}

// In [L,R] represent a prime by 0, a composite by its least prime.
void sieve_chunk(std::vector<I>& spf,I L,I R,const std::vector<I>& ps) {
    std::fill(spf.begin(),spf.end(),0);
    for (auto it=ps.rbegin();it!=ps.rend();++it) {
        I p=*it;
        if (p*p>R) continue;
        I start=std::max(p*p, ((L+p-1)/p)*p);
        for (I j=start;j<=R;j+=p) spf[j-L]=p;
    }
}

struct High {
    U num = 0;
    I where = 0;
    void add(U u,I n) {
        if (u>num) { num=u; where=n; }
    }
};

struct Run {
    I N,root;
    Envelope envelope;
    std::vector<I> ps;
    std::vector<I> last,large,spf;
    std::vector<U> diff;
    U sum=0, step=0, baseline=0;
    U alarms=0;
    std::ofstream out;
    bool trace;
    std::array<High,10> peaks{};

    explicit Run(I n,const std::string& path,bool detail) :
        N(n), root(0), envelope(n), spf(chunk), diff(chunk+2),
        out(path), trace(detail) {
        while ((root+1)*(root+1)<=N) ++root;
        ps=small_primes(root);
        last.assign(root+1,0);
        large.reserve(std::max<I>(32,N/16));
        require(out.good(),"cannot open output");
    }

    // For primes greater than root the first hit is the prime itself,
    // with an unbounded interval. The integer 1 uses the same rule.
    void primes_into(I L,I R) {
        auto pulses=[&](I d,U w) {
            if (d>=R || !w) return;
            I from = L>d ? L-d : 1;
            auto it=std::lower_bound(large.begin(),large.end(),from);
            auto en=std::upper_bound(it,large.end(),R-d);
            for (;it!=en;++it) diff[(*it+d)-L]+=w;
        };
        pulses(1,unit);
        pulses(2,envelope.knots.front().s-unit);
        const auto& k=envelope.knots;
        for (std::size_t i=1;i<k.size() && k[i].d<R;++i)
            pulses(k[i].d+1,k[i].s-k[i-1].s);
    }

    void add_window(I t,I L,I R) {
        if (t==0 || t==R) return;
        I start=std::max(L,t+1);
        envelope.window(diff.data()+(start-L),t,start,R);
    }

    void process(I L,I R) {
        sieve_chunk(spf,L,R,ps);
        for (I a=L;a<=R;++a) {
            I p=spf[a-L];
            if (a==1 || (!p && a>root)) {
                large.push_back(a);
            } else {
                if (!p) p=a;
                add_window(last[p],L,a);
                last[p]=a;
            }
        }
        for (I p:ps) add_window(last[p],L,R);
        primes_into(L,R);

        for (I n=L;n<=R;++n) {
            step+=diff[n-L];
            sum+=step;
            if (n>=2) {
                require(sum>=unit && sum<unit*29,"aggregate out of range");
                U excess = (sum>baseline ? sum-baseline : 0);
                if (trace) out<<n<<" "<<sum<<" "<<baseline<<"\n";
                if (n>=7) {
                    int idx=0;
                    for (I t=n;t>=10;t/=10) ++idx;
                    peaks[idx].add(excess,n);
                    if (excess >= unit/10000*9694) {
                        ++alarms;
                        if (!trace) out<<n<<" "<<sum<<" "<<baseline<<"\n";
                    }
                }
                if (!spf[n-L]) baseline+=unit/n;
            }
        }
        I len=R-L+1;
        U tail0=diff[len], tail1=diff[len+1];
        std::fill(diff.begin(),diff.end(),0);
        diff[0]=tail0;
        diff[1]=tail1;
    }

    void execute() {
        for (I L=1;L<=N;L+=chunk) {
            I R=std::min<I>(N,L+chunk-1);
            process(L,R);
            if (R%(256*chunk)==0) std::cerr<<"through "<<R<<", flags "<<alarms<<"\n";
        }
        out.close();
        require(!out.fail(),"output failed");
        std::cout<<"certifier N "<<N<<" scale "<<unit<<" pieces "<<pieces
                 <<" chunk "<<chunk<<"\n";
        std::cout<<"primes "<<large.size()+ps.size()-1<<" flags "<<alarms<<"\n";
        for (std::size_t i=0;i<peaks.size();++i) if (peaks[i].where)
            std::cout<<"decade "<<i<<" peak_n "<<peaks[i].where<<" numerator "
                     <<peaks[i].num<<" approx "<<double(peaks[i].num)/unit<<"\n";
    }
};

int main(int argc,char** argv) {
    try {
        require(argc==3 || (argc==4 && std::string(argv[3])=="--trace"),
                "usage: scan N output.txt [--trace]");
        auto n=std::stoull(argv[1]);
        require(n>=2 && n<=maximum,"N out of range");
        auto begin=std::chrono::steady_clock::now();
        Run run(I(n),argv[2],argc==4);
        run.execute();
        std::cout<<"elapsed "
                 <<std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()
                 <<" seconds\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
