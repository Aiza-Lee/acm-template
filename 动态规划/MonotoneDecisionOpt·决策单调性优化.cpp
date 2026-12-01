#include "aizalib.h"
/*
 * Monotone Decision Optimization (决策单调性优化)
 *
 * Overview:
 *     提供无状态封装的决策单调性（opt[i] <= opt[i + 1]）通用优化函数：
 *     1. dcdp: 离线/分层分治，O(N log N)，不限 0/1-based、j < i 或 j <= i、min/max。
 *     2. dcdp_mo: 分治 + 莫队双指针，O(N log N)，用于区间代价无法 O(1) 求值。
 *     3. binary_queue_dp: 1D1D 在线二分队列，O(N log N)，用于自依赖转移 f[i] =
 *        opt_{j < i}(f[j] + w(j, i))。
 *
 * API:
 *     dcdp(l, r, ql, qr, inf, f, opt, eval, gap, better)              —
 *         离线/分层分治求解 f[l..r]
 *     dcdp_mo(l, r, ql, qr, inf, f, opt, add, del, eval, gap, better) —
 *         莫队双指针分治求解 f[l..r]
 *     binary_queue_dp(n, inf, base0, w, better)                       —
 *         1D1D — 二分队列求解 f[0..n]，返回 {f, opt}
 *
 * Notes:
 *     1. gap = 1 表示转移要求 j < i（区间 [j + 1, i]），gap = 0 表示允许 j <=
 *        i（区间 [j, i]）。
 *     2. 求 min 时传 inf = +INF、better = std::less<>{}；求 max 时传 inf = -INF、
 *        better = std::greater<>{}。
 *     3. 多层 DP f[t][i] = opt(f[t - 1][j] + w(j, i)) 只需滚动 prev/cur
 *        数组并在每层调用 dcdp / dcdp_mo。
 *     4. 若存在自依赖且代价需双指针维护，可将 binary_queue_dp 换为 CDQ 套
 *        dcdp_mo（O(N log^2 N)）。
 *
 * Related:
 *     1-文字资料/动态规划/四边形不等式.tex — 四边形不等式判定与 Knuth / CDQ
 *     速查片段
 */

template<class T, class Eval, class Cmp = std::less<>>
void dcdp(int l, int r, int ql, int qr, T inf,
          std::vector<T>& f, std::vector<int>& opt,
          Eval&& eval, int gap = 1, Cmp better = {}) {
    if (l > r) return;
    int mid = (l + r) >> 1;
    int rr = std::min(qr, mid - gap);
    T best = inf;
    int pos = -1, split = ql;
    rep(j, ql, rr) {
        T cur = eval(j, mid);
        if (better(cur, best)) {
            best = cur;
            pos = split = j;
        }
    }
    f[mid] = best;
    opt[mid] = pos;
    dcdp(l, mid - 1, ql, split, inf, f, opt, eval, gap, better);
    dcdp(mid + 1, r, split, qr, inf, f, opt, eval, gap, better);
}

template<class T, class Add, class Del, class Eval, class Cmp = std::less<>>
void dcdp_mo(int l, int r, int ql, int qr, T inf,
             std::vector<T>& f, std::vector<int>& opt,
             Add&& add, Del&& del, Eval&& eval, int gap = 1, Cmp better = {}) {
    int cur_l = 1, cur_r = 0;
    auto move_to = [&](int tl, int tr) {
        while (cur_l > tl) add(--cur_l);
        while (cur_r < tr) add(++cur_r);
        while (cur_l < tl) del(cur_l++);
        while (cur_r > tr) del(cur_r--);
    };
    auto dfs = [&](auto& self, int sl, int sr, int sql, int sqr) -> void {
        if (sl > sr) return;
        int mid = (sl + sr) >> 1;
        int rr = std::min(sqr, mid - gap);
        T best = inf;
        int pos = -1, split = sql;
        rep(j, sql, rr) {
            move_to(j + gap, mid);
            T cur = eval(j, mid);
            if (better(cur, best)) {
                best = cur;
                pos = split = j;
            }
        }
        f[mid] = best;
        opt[mid] = pos;
        self(self, sl, mid - 1, sql, split);
        self(self, mid + 1, sr, split, sqr);
    };
    dfs(dfs, l, r, ql, qr);
    while (cur_l <= cur_r) del(cur_l++);
}

template<class T, class W, class Cmp = std::less<>>
auto binary_queue_dp(int n, T inf, T base0, W&& w, Cmp better = {})
    -> std::pair<std::vector<T>, std::vector<int>> {
    struct Seg { int j, l, r; };
    std::vector<T> f(n + 1, inf);
    std::vector<int> opt(n + 1, -1);
    f[0] = base0;
    if (n <= 0 || base0 == inf) return {std::move(f), std::move(opt)};

    auto eval = [&](int j, int i) -> T {
        if (f[j] == inf) return inf;
        T d = w(j, i);
        return d == inf ? inf : f[j] + d;
    };

    std::deque<Seg> q;
    q.push_back({0, 1, n});
    rep(i, 1, n) {
        while (!q.empty() && q.front().r < i) q.pop_front();
        if (!q.empty()) {
            T val = eval(q.front().j, i);
            if (better(val, f[i])) {
                f[i] = val;
                opt[i] = q.front().j;
            }
        }
        if (i == n) break;
        if (!q.empty()) {
            if (q.front().r == i) q.pop_front();
            else q.front().l = i + 1;
        }
        if (f[i] == inf) continue;

        while (!q.empty()) {
            auto& bk = q.back();
            if (better(eval(i, bk.l), eval(bk.j, bk.l))) q.pop_back();
            else break;
        }
        if (q.empty()) {
            q.push_back({i, i + 1, n});
        } else {
            auto& bk = q.back();
            int l = bk.l + 1, r = bk.r, pos = bk.r + 1;
            while (l <= r) {
                int mid = (l + r) >> 1;
                if (better(eval(i, mid), eval(bk.j, mid))) pos = mid, r = mid - 1;
                else l = mid + 1;
            }
            if (pos <= bk.r) bk.r = pos - 1;
            if (pos <= n) q.push_back({i, pos, n});
        }
    }
    return {std::move(f), std::move(opt)};
}
