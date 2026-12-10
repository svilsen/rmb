#include <algorithm>
#include <cstdint>
#include <vector>
#include <bit>
#include <map>

#include <rmb/restricted_manhattan_ball.hpp>

namespace rmb {
    ////
    // 
    namespace {
        std::uint64_t inverse_odd(const std::uint64_t a) {
            std::uint64_t x = a;
            for (int i = 0; i < 5; i++) {
                x *= 2 - a * x;
            }

            return x;
        }

        struct ModInt {
            std::uint64_t odd = 1;
            int twos = 0;

            void mul(const std::uint64_t x) {
                const int t = std::countr_zero(x);
                odd *= x >> t;
                twos += t;
            }

            void div(const std::uint64_t x) {
                const int t = std::countr_zero(x);
                odd *= inverse_odd(x >> t);
                twos -= t;
            }

            std::uint64_t value() const {
                return (twos >= 64) ? 0 : (odd << twos);
            }
        };
    }

    std::uint64_t choose(
        const std::uint64_t & n,
        std::uint64_t k
    ) {
        if (k > n) {
            return 0;
        }

        if (k > n - k) {
            k = n - k;
        }

        ModInt res;
        for (std::uint64_t i = 1; i <= k; i++) {
            res.mul(n - k + i);
            res.div(i);
        }

        return res.value();
    }

    namespace {
        //
        std::int64_t r_st(
            const std::uint64_t & r,
            const std::vector<std::uint64_t> & km,
            const std::vector<std::uint64_t> & kp,
            const std::vector<std::int64_t> & c,
            const std::uint64_t & s_bits,
            const std::uint64_t & t_bits
        ) {
            std::int64_t n = static_cast<std::int64_t>(r);
            for (std::uint64_t i = 0; i < km.size(); i++) {
                if (t_bits >> i & 1) {
                    n -= static_cast<std::int64_t>(km[i]) + c[i] + 1;
                } else if (s_bits >> i & 1) {
                    n -= static_cast<std::int64_t>(kp[i]) - c[i] + 1;
                }
            }

            return n;
        }

        //
        void create_md(
            std::uint64_t & _md,
            const std::uint64_t & d,
            const std::vector<std::uint64_t> & km,
            const std::vector<std::uint64_t> & kp,
            const std::vector<std::int64_t> & c
        ) {
            for (std::uint64_t i = 0; i < d; i++) {
                std::uint64_t a = km[i] + c[i];
                std::uint64_t b = kp[i] - c[i];

                const std::uint64_t m = std::max(a, b);
                _md += m;
            }
        }

        //
        void create_md_ab(
            std::uint64_t & _md,
            std::vector<std::uint64_t> & _a,
            std::vector<std::uint64_t> & _b,
            const std::uint64_t & d,
            const std::vector<std::uint64_t> & km,
            const std::vector<std::uint64_t> & kp,
            const std::vector<std::int64_t> & c
        ) {
            for (std::uint64_t i = 0; i < d; i++) {
                _a[i] = km[i] + c[i];
                _b[i] = kp[i] - c[i];

                const std::uint64_t m = std::max(_a[i], _b[i]);
                _md += m;
            }
        }
    }

    ////
    //
    void create_grp(
        std::map<std::pair<std::uint64_t, std::uint64_t>, std::uint64_t> & _groups,
        std::uint64_t & _md,
        const std::uint64_t & d,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        for (std::uint64_t i = 0; i < d; i++) {
            std::uint64_t a = km[i] + c[i];
            std::uint64_t b = kp[i] - c[i];

            _groups[{std::min(a, b), std::max(a, b)}]++;
            _md += std::max(a, b);
        }
    }

    namespace {
        struct Choice {
            std::uint64_t s;
            std::uint64_t cost;
            std::uint64_t weight;
        };

        void choices_grp(
            std::vector<std::vector<Choice>> & _choices,
            const std::map<std::pair<std::uint64_t, std::uint64_t>, std::uint64_t> & groups,
            const std::uint64_t & r
        ) {
            for (const auto & [ab, m] : groups) {
                const auto [a, b] = ab;

                std::vector<Choice> choices;
                const std::uint64_t t_max = std::min(m, r / (a + 1));
                for (std::uint64_t t = 0; t <= t_max; t++) {
                    const std::uint64_t ta = t * (a + 1);
                    const std::uint64_t rem = r - ta;

                    const std::uint64_t u_max = std::min(m - t, rem / (b + 1));
                    for (std::uint64_t u = 0; u <= u_max; u++) {
                        const std::uint64_t q  = ta + u * (b + 1);
                        const std::uint64_t qp = choose(m, t) * choose(m - t, u);

                        choices.push_back(Choice{t + u, q, qp});
                    }
                }

                _choices.push_back(std::move(choices));
            }
        }
    }

    ////
    //
    std::uint64_t bruteforce(
        const std::uint64_t & d,
        const std::uint64_t & r,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        ////
        //
        std::vector<std::uint64_t> a(d), b(d);
        std::uint64_t md = 0;
        create_md_ab(md, a, b, d, km, kp, c);

        //
        const std::uint64_t r_adj = std::min(r, md);
        const std::uint64_t last = d - 1;

        //
        std::vector<std::int64_t> o(last);
        std::vector<std::uint64_t> rem(d);
        rem[0] = r_adj;

        ////
        //
        std::uint64_t cnt = 0;
        std::uint64_t i = 0;
        bool done = false;
        while (!done) {
            //
            for (std::uint64_t j = i; j < last; j++) {
                const std::uint64_t left = std::min(a[j], rem[j]);
                o[j] = -static_cast<std::int64_t>(left);
                rem[j + 1] = rem[j] - left;
            }

            //
            cnt += std::min(a[last], rem[last]) + std::min(b[last], rem[last]) + 1;

            //
            i = last;
            while (true) {
                if (i == 0) {
                    done = true;
                    break;
                }

                i--;
                if (o[i] < static_cast<std::int64_t>(std::min(b[i], rem[i]))) {
                    o[i]++;
                    break;
                }
            }

            //
            if (!done) {
                const std::uint64_t abs_o = (o[i] < 0) ? static_cast<std::uint64_t>(-o[i]) : static_cast<std::uint64_t>(o[i]);
                rem[i + 1] = rem[i] - abs_o;
                i++;
            }
        }

        return cnt;
    }

    ////
    //
    std::uint64_t inner_sum(
        const std::uint64_t & d,
        const std::uint64_t & s,
        const std::uint64_t & n
    ) {
        //
        const std::uint64_t i_max = std::min(d - s, n);

        ModInt p;
        ModInt q;
        for (std::uint64_t i = 1; i <= d; i++) {
            q.mul(n + i);
            q.div(i);
        }

        //
        std::uint64_t inner = 0;
        for (std::uint64_t i = 0; i <= i_max; i++) {
            inner += p.value() * q.value();
            if (i < i_max) {
                p.mul(d - s - i);
                p.div(i + 1);

                q.mul(n - i);
                q.div(n - i + d);
            }
        }

        return inner;
    }

    //
    std::uint64_t exact(
        const std::uint64_t & d,
        const std::uint64_t & r,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        ////
        //
        std::uint64_t md = 0;
        create_md(md, d, km, kp, c);

        //
        const std::uint64_t r_adj = std::min(r, md);

        //
        std::uint64_t total = 0;
        for (std::uint64_t s_bits = 0; s_bits < (std::uint64_t{1} << d); s_bits++) {
            const std::uint64_t s = std::popcount(s_bits);

            for (std::uint64_t t_sub = s_bits; ; t_sub = (t_sub - 1) & s_bits) {
                const std::int64_t n = r_st(r_adj, km, kp, c, s_bits, t_sub);
                if (n >= 0) {
                    const std::uint64_t inner = inner_sum(d, s, static_cast<std::uint64_t>(n));
                    if (s % 2) {
                        total -= inner;
                    } else {
                        total += inner;
                    }
                }

                if (t_sub == 0) {
                    break;
                }
            }
        }

        return total;
    }

    //
    std::uint64_t exact_grp(
        const std::uint64_t & d,
        const std::uint64_t & r,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        ////
        //
        std::map<std::pair<std::uint64_t, std::uint64_t>, std::uint64_t> groups;
        std::uint64_t md = 0;
        create_grp(groups, md, d, km, kp, c);

        //
        std::uint64_t r_adj = std::min(r, md);

        //
        std::vector<std::vector<Choice>> choices;
        choices_grp(choices, groups, r_adj);

        ////
        //
        std::vector<std::size_t> indices(groups.size(), 0);

        //
        std::uint64_t total = 0;
        bool done = false;
        while (!done) {
            ////
            //
            std::uint64_t s = 0, cost = 0, weight = 1;
            for (std::size_t i = 0; i < indices.size(); i++) {
                Choice & choice = choices[i][indices[i]];
                s += choice.s;
                cost += choice.cost;
                weight *= choice.weight;
            }

            //
            if (cost <= r_adj) {
                std::uint64_t n = r_adj - cost;
                std::uint64_t inner = inner_sum(d, s, n);

                std::uint64_t contribution = weight * inner;
                if (s % 2) {
                    total -= contribution;
                } else {
                    total += contribution;
                }
            }

            //
            for (std::size_t i = 0; i < indices.size(); i++) {
                if (++indices[i] < choices[i].size()) {
                    break;
                }

                indices[i] = 0;
                if (i == indices.size() - 1) {
                    done = true;
                }
            }
        }

        return total;
    }

    ////
    //
    std::uint64_t dp(
        const std::uint64_t & d,
        const std::uint64_t & r,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        ////
        //
        std::vector<std::uint64_t> a(d), b(d);
        std::uint64_t md = 0;
        create_md_ab(md, a, b, d, km, kp, c);

        //
        const std::uint64_t r_adj = std::min(r, md);
        std::vector<std::uint64_t> crt(r_adj + 1, 0);
        std::vector<std::uint64_t> nxt(r_adj + 1, 0);

        //
        crt[0] = 1;
        std::uint64_t rch = 0;
        for (std::uint64_t i = 0; i < d; i++) {
            rch += std::max(a[i], b[i]);
            const std::uint64_t jmax = std::min(r_adj, rch);

            std::uint64_t wa = 0, wb = 0;
            for (std::uint64_t j = 0; j <= jmax; j++) {
                if (j > 0) {
                    if (j > a[i]) {
                        wa -= crt[j - a[i] - 1];
                    }

                    wa += crt[j - 1];
                }

                if (j > 0) {
                    if (j > b[i]) {
                        wb -= crt[j - b[i] - 1];
                    }

                    wb += crt[j - 1];
                }

                nxt[j] = crt[j] + wa + wb;
            }

            std::fill(nxt.begin() + jmax + 1, nxt.end(), 0);
            crt.swap(nxt);
        }

        std::uint64_t count = 0;
        for (const std::uint64_t x : crt) {
            count += x;
        }

        return count;
    }

    //
    std::uint64_t dp_grp(
        const std::uint64_t & d,
        const std::uint64_t & r,
        const std::vector<std::uint64_t> & km,
        const std::vector<std::uint64_t> & kp,
        const std::vector<std::int64_t> & c
    ) {
        ////
        //
        std::map<std::pair<std::uint64_t, std::uint64_t>, std::uint64_t> groups;
        std::uint64_t md = 0;
        create_grp(groups, md, d, km, kp, c);

        //
        const std::uint64_t r_adj = std::min(r, md);
        std::vector<std::uint64_t> crt(r_adj + 1, 0);
        std::vector<std::uint64_t> nxt(r_adj + 1, 0);

        //
        crt[0] = 1;
        std::uint64_t rch = 0;
        for (const auto & [ab, multiplicity] : groups) {
            ////
            //
            const auto [a, b] = ab;
            for (std::uint64_t k = 0; k < multiplicity; k++) {
                ////
                //
                rch += std::max(a, b);
                const std::uint64_t jmax = std::min(r_adj, rch);

                //
                std::uint64_t wa = 0, wb = 0;
                for (std::uint64_t j = 0; j <= jmax; j++) {
                    if (j > 0) {
                        if (j > a) {
                            wa -= crt[j - a - 1];
                        }

                        wa += crt[j - 1];
                    }

                    if (j > 0) {
                        if (j > b) {
                            wb -= crt[j - b - 1];
                        }

                        wb += crt[j - 1];
                    }

                    nxt[j] = crt[j] + wa + wb;
                }

                //
                std::fill(nxt.begin() + jmax + 1, nxt.end(), 0);
                crt.swap(nxt);
            }
        }

        ////
        //
        std::uint64_t count = 0;
        for (const std::uint64_t x : crt) {
            count += x;
        }

        //
        return count;
    }
}
