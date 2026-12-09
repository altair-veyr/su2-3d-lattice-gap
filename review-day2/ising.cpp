// Finite-torus transfer for Ising boundary conditions dual to gauge flux.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct Slice {
    int a, b, n, size, fx, fy;
    std::vector<int> walls;
    std::vector<std::array<int, 2>> reps;

    Slice(int a, int b, int fx, int fy)
        : a(a), b(b), n(a*b), size(1 << n), fx(fx), fy(fy), walls(size) {
        std::vector<bool> seen(size);
        for (int s = 0; s < size; ++s) {
            for (int x = 0; x < a; ++x)
                for (int y = 0; y < b; ++y) {
                    int p = bit(s, x, y);
                    walls[s] += (p != bit(s, x+1, y)) + (p != bit(s, x, y+1));
                }
            if (seen[s]) continue;
            int count = 0;
            int swaps = (a == b && fx == fy) ? 2 : 1;
            for (int swap = 0; swap < swaps; ++swap)
                for (int sx : {-1, 1})
                    for (int sy : {-1, 1})
                        for (int dx = 0; dx < a; ++dx)
                            for (int dy = 0; dy < b; ++dy) {
                                int t = 0;
                                for (int x = 0; x < a; ++x)
                                    for (int y = 0; y < b; ++y) {
                                        int tx = swap ? y : x;
                                        int ty = swap ? x : y;
                                        t |= bit(s, sx*tx+dx, sy*ty+dy) << (x*b+y);
                                    }
                                for (int q : {t, t ^ (size-1)})
                                    if (!seen[q]) {
                                        seen[q] = true;
                                        ++count;
                                    }
                            }
            reps.push_back({s, count});
        }
    }

    int bit(int s, int x, int y) const {
        int sign = 0;
        if (x < 0) { x += a; sign ^= fx; }
        if (x >= a) { x -= a; sign ^= fx; }
        if (y < 0) { y += b; sign ^= fy; }
        if (y >= b) { y -= b; sign ^= fy; }
        return ((s >> (x*b+y)) & 1) ^ sign;
    }

    void kernel(std::vector<double>& v, double u) const {
        for (int stride = 1; stride < size; stride *= 2)
            for (int block = 0; block < size; block += 2*stride)
                for (int j = block; j < block+stride; ++j) {
                    double left = v[j], right = v[j+stride];
                    v[j] = left + u*right;
                    v[j+stride] = right + u*left;
                }
    }

    std::array<double, 2> traces(int time, double u) const {
        std::vector<double> power(2*n+1, 1), weight(size);
        for (int k = 1; k <= 2*n; ++k) power[k] = power[k-1]*u;
        for (int s = 0; s < size; ++s) weight[s] = power[walls[s]];
        double periodic = 0, twisted = 0;
        #pragma omp parallel reduction(+:periodic,twisted)
        {
            std::vector<double> v(size);
            #pragma omp for schedule(static)
            for (std::size_t i = 0; i < reps.size(); ++i) {
                auto [s, count] = reps[i];
                for (int t = 0; t < size; ++t)
                    v[t] = power[std::popcount(static_cast<unsigned>(s^t))];
                for (int step = 1; step < time/2; ++step) {
                    for (int t = 0; t < size; ++t) v[t] *= weight[t];
                    kernel(v, u);
                }
                double p = 0, q = 0;
                if (time == 1) {
                    p = 1;
                    q = power[n];
                } else if (time % 2 == 0) {
                    for (int t = 0; t < size; ++t) {
                        double wv = weight[t]*v[t];
                        p += wv*v[t];
                        q += wv*v[t^(size-1)];
                    }
                } else {
                    auto other = v;
                    for (int t = 0; t < size; ++t) other[t] *= weight[t];
                    kernel(other, u);
                    for (int t = 0; t < size; ++t) {
                        double wv = weight[t]*v[t];
                        p += wv*other[t];
                        q += wv*other[t^(size-1)];
                    }
                }
                periodic += count*weight[s]*p;
                twisted += count*weight[s]*q;
            }
        }
        return {periodic/2, twisted/2};
    }
};

int main(int argc, char** argv) {
    if (argc < 5) return 2;
    int a = std::atoi(argv[1]), b = std::atoi(argv[2]), t = std::atoi(argv[3]);
    if (a < 1 || b < a || t < b || a*b > 20) return 2;
    Slice pp(a,b,0,0), ap(a,b,1,0), aa(a,b,1,1);
    Slice pa(a == b ? 2 : a, a == b ? 2 : b, 0, 1);
    for (int i = 4; i < argc; ++i) {
        double beta = std::atof(argv[i]), u = std::tanh(beta);
        auto p = pp.traces(t,u);
        auto x = ap.traces(t,u);
        auto y = a == b ? x : pa.traces(t,u);
        auto z = aa.traces(t,u);
        std::printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                    beta, p[0], p[1], y[0], y[1], x[0], x[1], z[0], z[1]);
        std::fflush(stdout);
    }
}
