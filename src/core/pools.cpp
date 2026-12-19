#include "core/pools.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

namespace openprimer {

namespace {

constexpr double same = 1e-9;

bool less_by(const double *a, const double *b, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(a[i] - b[i]) > same) {
            return a[i] < b[i];
        }
    }
    return false;
}

bool stopped(const Control &control) {
    try {
        if (control.cancel != nullptr && control.cancel->cancelled()) {
            return true;
        }
        if (control.deadline && Clock::now() >= *control.deadline) {
            return true;
        }
        if (control.poll) {
            control.poll();
        }
    } catch (const Cancelled &) {
        return true;
    } catch (const TimedOut &) {
        return true;
    }
    return false;
}

using Bits = std::vector<std::uint64_t>;

// What one pool adds to the costs.
struct Part {
    std::size_t size = 0;
    double strong = 0;
    double worst = 0;
    Bits cover;
};

class Divider {
public:
    Divider(const PoolProblem &problem, const Control &control)
        : problem_(problem), control_(control),
          words_((problem.weight.size() + 63) / 64), seen_(problem.primers, 0),
          flag_(problem.primers, 0), by_first_(problem.primers) {
        for (std::size_t u = 0; u < problem.first.size(); ++u) {
            by_first_[problem.first[u]].push_back(
                static_cast<std::uint32_t>(u));
        }
        unit_bits_.assign(problem.first.size(), Bits(words_, 0));
        for (std::size_t u = 0; u < problem.first.size(); ++u) {
            for (const std::uint32_t pattern : problem.patterns[u]) {
                unit_bits_[u][pattern / 64] |= std::uint64_t{1}
                                               << (pattern % 64);
            }
        }
    }

    PoolResult divide() {
        const auto &blocks = problem_.blocks;
        std::size_t needed = 0;
        {
            std::vector<char> in(problem_.primers, 0);
            for (const auto &block : blocks) {
                for (const std::uint32_t primer : block) {
                    if (in[primer] == 0) {
                        in[primer] = 1;
                        ++needed;
                    }
                }
            }
        }
        const std::size_t capacity = problem_.capacity;
        std::vector<std::vector<std::uint32_t>> orders = start_orders();
        for (std::size_t k =
                 std::max<std::size_t>(1, (needed + capacity - 1) / capacity);
             k <= blocks.size(); ++k) {
            const std::size_t from =
                problem_.balance ? (needed + k - 1) / k : capacity;
            for (std::size_t limit = from; limit <= capacity; ++limit) {
                std::vector<std::vector<std::uint32_t>> packed;
                for (const auto &order : orders) {
                    auto at = pack(order, k, limit);
                    if (!at.empty() && std::find(packed.begin(), packed.end(),
                                                 at) == packed.end()) {
                        packed.push_back(std::move(at));
                    }
                }
                if (packed.empty()) {
                    continue;
                }
                return best_of(packed, k, limit);
            }
        }
        throw std::runtime_error("The primers cannot be divided into pools.");
    }

    PoolCost cost_of(const std::vector<std::uint32_t> &at, std::size_t k) {
        std::vector<Part> parts(k);
        std::vector<std::vector<std::uint32_t>> members = members_of(at, k);
        for (std::size_t i = 0; i < k; ++i) {
            parts[i] = part_of(members[i]);
        }
        return total(parts);
    }

private:
    // the orders in which blocks are packed: by size, then random ones
    std::vector<std::vector<std::uint32_t>> start_orders() const {
        const std::size_t n = problem_.blocks.size();
        std::vector<std::uint32_t> by_size(n);
        std::iota(by_size.begin(), by_size.end(), 0U);
        std::stable_sort(by_size.begin(), by_size.end(),
                         [&](std::uint32_t a, std::uint32_t b) {
                             return problem_.blocks[a].size() >
                                    problem_.blocks[b].size();
                         });
        std::vector<std::vector<std::uint32_t>> orders{by_size};
        std::mt19937_64 rng(problem_.seed);
        for (std::size_t s = 0; s < problem_.starts; ++s) {
            std::vector<std::uint32_t> order(n);
            std::iota(order.begin(), order.end(), 0U);
            for (std::size_t i = n; i > 1; --i) {
                // an unbiased draw from [0, i) that does not depend on the
                // standard library
                const std::uint64_t bound = i;
                const std::uint64_t limit =
                    std::numeric_limits<std::uint64_t>::max() -
                    std::numeric_limits<std::uint64_t>::max() % bound;
                std::uint64_t draw = rng();
                while (draw >= limit) {
                    draw = rng();
                }
                std::swap(order[i - 1], order[draw % bound]);
            }
            orders.push_back(std::move(order));
        }
        return orders;
    }

    // the primers of the blocks of a pool, each once
    std::vector<std::uint32_t>
    members_with(const std::vector<std::uint32_t> &blocks, std::uint32_t skip,
                 std::uint32_t add) {
        ++stamp_;
        std::vector<std::uint32_t> result;
        auto take = [&](std::uint32_t block) {
            for (const std::uint32_t primer : problem_.blocks[block]) {
                if (seen_[primer] != stamp_) {
                    seen_[primer] = stamp_;
                    result.push_back(primer);
                }
            }
        };
        for (const std::uint32_t block : blocks) {
            if (block != skip) {
                take(block);
            }
        }
        if (add != none) {
            take(add);
        }
        return result;
    }

    std::vector<std::vector<std::uint32_t>>
    members_of(const std::vector<std::uint32_t> &at, std::size_t k) {
        std::vector<std::vector<std::uint32_t>> blocks(k);
        for (std::size_t b = 0; b < at.size(); ++b) {
            blocks[at[b]].push_back(static_cast<std::uint32_t>(b));
        }
        std::vector<std::vector<std::uint32_t>> result(k);
        for (std::size_t i = 0; i < k; ++i) {
            result[i] = members_with(blocks[i], none, none);
        }
        return result;
    }

    double energy(std::uint32_t a, std::uint32_t b) const {
        return problem_
            .energy[static_cast<std::size_t>(a) * problem_.primers + b];
    }

    // the dimers within a pool
    void dimers(const std::vector<std::uint32_t> &members, Part &part) const {
        part.strong = 0;
        double lowest = 0;
        for (std::size_t i = 0; i < members.size(); ++i) {
            for (std::size_t j = i + 1; j < members.size(); ++j) {
                const double e = energy(members[i], members[j]);
                if (e < problem_.cutoff) {
                    part.strong += 1;
                }
                lowest = std::min(lowest, e);
            }
        }
        part.worst = -lowest;
    }

    // the patterns that a pool of these primers amplifies
    void cover(const std::vector<std::uint32_t> &members, Part &part) {
        part.cover.assign(words_, 0);
        for (const std::uint32_t primer : members) {
            flag_[primer] = 1;
        }
        for (const std::uint32_t primer : members) {
            for (const std::uint32_t u : by_first_[primer]) {
                if (flag_[problem_.second[u]] != 0) {
                    for (std::size_t w = 0; w < words_; ++w) {
                        part.cover[w] |= unit_bits_[u][w];
                    }
                }
            }
        }
        for (const std::uint32_t primer : members) {
            flag_[primer] = 0;
        }
    }

    Part part_of(const std::vector<std::uint32_t> &members) {
        Part part;
        part.size = members.size();
        dimers(members, part);
        cover(members, part);
        return part;
    }

    // the weight of the patterns that more than one of the covers has
    double several(const std::vector<Part> &parts, const Part *skip_a,
                   const Part *skip_b, const Part *add_a,
                   const Part *add_b) const {
        double sum = 0;
        for (std::size_t w = 0; w < words_; ++w) {
            std::uint64_t once = 0;
            std::uint64_t multi = 0;
            auto add = [&](const Part &p) {
                multi |= once & p.cover[w];
                once |= p.cover[w];
            };
            for (const Part &p : parts) {
                if (&p != skip_a && &p != skip_b) {
                    add(p);
                }
            }
            if (add_a != nullptr) {
                add(*add_a);
            }
            if (add_b != nullptr) {
                add(*add_b);
            }
            while (multi != 0) {
                const auto bit =
                    static_cast<std::size_t>(std::countr_zero(multi));
                sum += problem_.weight[w * 64 + bit];
                multi &= multi - 1;
            }
        }
        return sum;
    }

    PoolCost total(const std::vector<Part> &parts) const {
        double pools = 0;
        double primers = 0;
        double strong = 0;
        double worst = 0;
        for (const Part &p : parts) {
            pools += p.size > 0 ? 1 : 0;
            primers += static_cast<double>(p.size);
            strong += p.strong;
            worst += p.worst;
        }
        return {pools, primers, strong,
                several(parts, nullptr, nullptr, nullptr, nullptr), worst};
    }

    // Places the blocks into `k` pools of at most `limit` primers: where it
    // adds the fewest primers, then the fewest strong dimers, then into the
    // smallest pool. Empty if a block fits nowhere.
    std::vector<std::uint32_t> pack(const std::vector<std::uint32_t> &order,
                                    std::size_t k, std::size_t limit) {
        std::vector<std::vector<std::uint32_t>> pools(k);
        std::vector<std::uint32_t> at(problem_.blocks.size(), 0);
        for (const std::uint32_t block : order) {
            std::size_t best = k;
            std::size_t best_new = 0;
            double best_strong = 0;
            for (std::size_t j = 0; j < k; ++j) {
                ++stamp_;
                for (const std::uint32_t primer : pools[j]) {
                    seen_[primer] = stamp_;
                }
                std::vector<std::uint32_t> added;
                for (const std::uint32_t primer : problem_.blocks[block]) {
                    if (seen_[primer] != stamp_) {
                        seen_[primer] = stamp_;
                        added.push_back(primer);
                    }
                }
                if (pools[j].size() + added.size() > limit) {
                    continue;
                }
                double strong = 0;
                for (const std::uint32_t a : added) {
                    for (const std::uint32_t b : pools[j]) {
                        strong += energy(a, b) < problem_.cutoff ? 1 : 0;
                    }
                }
                const bool better = best == k || added.size() < best_new ||
                                    (added.size() == best_new &&
                                     (strong < best_strong ||
                                      (strong == best_strong &&
                                       pools[j].size() < pools[best].size())));
                if (better) {
                    best = j;
                    best_new = added.size();
                    best_strong = strong;
                }
            }
            if (best == k) {
                return {};
            }
            ++stamp_;
            for (const std::uint32_t primer : pools[best]) {
                seen_[primer] = stamp_;
            }
            for (const std::uint32_t primer : problem_.blocks[block]) {
                if (seen_[primer] != stamp_) {
                    seen_[primer] = stamp_;
                    pools[best].push_back(primer);
                }
            }
            at[block] = static_cast<std::uint32_t>(best);
        }
        return at;
    }

    struct Improved {
        std::vector<std::uint32_t> at;
        PoolCost cost;
    };

    // Moves single blocks and swaps two of them while that lowers the costs.
    // A candidate changes two pools: only these are scored again, and only as
    // far as it takes to see that the candidate is not better.
    Improved improve(std::vector<std::uint32_t> at, std::size_t k,
                     std::size_t limit, bool &interrupted) {
        const std::size_t n = problem_.blocks.size();
        std::vector<std::vector<std::uint32_t>> in_pool(k);
        for (std::size_t b = 0; b < n; ++b) {
            in_pool[at[b]].push_back(static_cast<std::uint32_t>(b));
        }
        std::vector<Part> parts(k);
        for (std::size_t i = 0; i < k; ++i) {
            parts[i] = part_of(members_with(in_pool[i], none, none));
        }
        PoolCost best = total(parts);
        std::size_t asked = 0;

        // takes the candidate if its costs are lower; `a` and `b` are the two
        // pools, with the blocks that they would hold
        auto take = [&](std::uint32_t a, std::uint32_t b,
                        std::vector<std::uint32_t> new_a,
                        std::vector<std::uint32_t> new_b) {
            std::vector<std::uint32_t> blocks_a = std::move(new_a);
            std::vector<std::uint32_t> blocks_b = std::move(new_b);
            const auto members_a = members_with(blocks_a, none, none);
            const auto members_b = members_with(blocks_b, none, none);
            if (members_a.size() > limit || members_b.size() > limit) {
                return false;
            }
            PoolCost cost{};
            for (std::size_t i = 0; i < k; ++i) {
                const std::size_t size = i == a   ? members_a.size()
                                         : i == b ? members_b.size()
                                                  : parts[i].size;
                cost[0] += size > 0 ? 1 : 0;
                cost[1] += static_cast<double>(size);
            }
            if (less_by(best.data(), cost.data(), 2)) {
                return false;
            }
            Part part_a;
            Part part_b;
            part_a.size = members_a.size();
            part_b.size = members_b.size();
            dimers(members_a, part_a);
            dimers(members_b, part_b);
            for (std::size_t i = 0; i < k; ++i) {
                cost[2] += i == a   ? part_a.strong
                           : i == b ? part_b.strong
                                    : parts[i].strong;
            }
            if (less_by(best.data(), cost.data(), 3)) {
                return false;
            }
            cover(members_a, part_a);
            cover(members_b, part_b);
            cost[3] = several(parts, &parts[a], &parts[b], &part_a, &part_b);
            for (std::size_t i = 0; i < k; ++i) {
                cost[4] += i == a   ? part_a.worst
                           : i == b ? part_b.worst
                                    : parts[i].worst;
            }
            if (!less_by(cost.data(), best.data(), 5)) {
                return false;
            }
            parts[a] = std::move(part_a);
            parts[b] = std::move(part_b);
            in_pool[a] = std::move(blocks_a);
            in_pool[b] = std::move(blocks_b);
            best = cost;
            return true;
        };
        auto without = [](std::vector<std::uint32_t> blocks,
                          std::uint32_t block) {
            blocks.erase(std::find(blocks.begin(), blocks.end(), block));
            return blocks;
        };
        auto with = [](std::vector<std::uint32_t> blocks, std::uint32_t block) {
            blocks.push_back(block);
            return blocks;
        };
        auto stop = [&]() {
            if (++asked % 64 == 0 && stopped(control_)) {
                interrupted = true;
            }
            return interrupted;
        };

        for (std::size_t pass = 0; pass < problem_.passes; ++pass) {
            bool changed = false;
            for (std::size_t i = 0; i < n && !interrupted; ++i) {
                for (std::size_t j = 0; j < k && !stop(); ++j) {
                    if (at[i] == j) {
                        continue;
                    }
                    const auto from = at[i];
                    const auto to = static_cast<std::uint32_t>(j);
                    const auto block = static_cast<std::uint32_t>(i);
                    if (take(from, to, without(in_pool[from], block),
                             with(in_pool[to], block))) {
                        at[i] = to;
                        changed = true;
                    }
                }
            }
            for (std::size_t i = 0; i + 1 < n && !interrupted; ++i) {
                for (std::size_t j = i + 1; j < n && !stop(); ++j) {
                    if (at[i] == at[j]) {
                        continue;
                    }
                    const auto a = at[i];
                    const auto b = at[j];
                    const auto bi = static_cast<std::uint32_t>(i);
                    const auto bj = static_cast<std::uint32_t>(j);
                    if (take(a, b, with(without(in_pool[a], bi), bj),
                             with(without(in_pool[b], bj), bi))) {
                        std::swap(at[i], at[j]);
                        changed = true;
                    }
                }
            }
            if (!changed || interrupted) {
                break;
            }
        }
        return {std::move(at), best};
    }

    PoolResult best_of(const std::vector<std::vector<std::uint32_t>> &packed,
                       std::size_t k, std::size_t limit) {
        std::vector<PoolCost> costs;
        costs.reserve(packed.size());
        for (const auto &at : packed) {
            costs.push_back(cost_of(at, k));
        }
        std::vector<std::size_t> ranked(packed.size());
        std::iota(ranked.begin(), ranked.end(), std::size_t{0});
        std::stable_sort(
            ranked.begin(), ranked.end(),
            [&](std::size_t a, std::size_t b) {
                return pool_cost_less(costs[a], costs[b]);
            });
        PoolResult result;
        result.at = packed[ranked[0]];
        result.cost = costs[ranked[0]];
        bool first = true;
        for (std::size_t r = 0; r < std::min(ranked.size(), problem_.improved);
             ++r) {
            if (!first && result.interrupted) {
                break;
            }
            bool interrupted = false;
            Improved better = improve(packed[ranked[r]], k, limit, interrupted);
            if (first || pool_cost_less(better.cost, result.cost)) {
                result.at = std::move(better.at);
                result.cost = better.cost;
            }
            first = false;
            result.interrupted = result.interrupted || interrupted;
        }
        result.pools = k;
        return result;
    }

    static constexpr std::uint32_t none = 0xFFFFFFFFU;

    const PoolProblem &problem_;
    const Control &control_;
    std::size_t words_;
    std::vector<std::uint32_t> seen_;
    std::uint32_t stamp_ = 0;
    std::vector<char> flag_;
    std::vector<std::vector<std::uint32_t>> by_first_;
    std::vector<Bits> unit_bits_;
};

void check(const PoolProblem &problem) {
    const std::size_t units = problem.first.size();
    if (problem.second.size() != units || problem.patterns.size() != units) {
        throw std::invalid_argument(
            "every unit needs two primers and patterns");
    }
    if (problem.energy.size() != problem.primers * problem.primers) {
        throw std::invalid_argument("the dimers must be primers x primers");
    }
    if (problem.capacity == 0) {
        throw std::invalid_argument("the capacity of a pool must be positive");
    }
    for (std::size_t u = 0; u < units; ++u) {
        if (problem.first[u] >= problem.primers ||
            problem.second[u] >= problem.primers) {
            throw std::invalid_argument("a unit has a primer that does not "
                                        "exist");
        }
        for (const std::uint32_t pattern : problem.patterns[u]) {
            if (pattern >= problem.weight.size()) {
                throw std::invalid_argument("a unit amplifies a pattern that "
                                            "does not exist");
            }
        }
    }
    for (const auto &block : problem.blocks) {
        for (const std::uint32_t primer : block) {
            if (primer >= problem.primers) {
                throw std::invalid_argument("a block has a primer that does "
                                            "not exist");
            }
        }
        std::vector<std::uint32_t> sorted(block);
        std::sort(sorted.begin(), sorted.end());
        const auto distinct = static_cast<std::size_t>(
            std::unique(sorted.begin(), sorted.end()) - sorted.begin());
        if (distinct > problem.capacity) {
            throw std::invalid_argument("a block has more primers than fit "
                                        "into a pool");
        }
    }
}

} // namespace

bool pool_cost_less(const PoolCost &a, const PoolCost &b) {
    return less_by(a.data(), b.data(), a.size());
}

PoolResult divide_into_pools(const PoolProblem &problem,
                             const Control &control) {
    check(problem);
    if (problem.blocks.empty()) {
        return {};
    }
    Divider divider(problem, control);
    return divider.divide();
}

PoolCost pool_costs(const PoolProblem &problem,
                    const std::vector<std::uint32_t> &at, std::size_t pools) {
    check(problem);
    if (at.size() != problem.blocks.size()) {
        throw std::invalid_argument("every block needs a pool");
    }
    for (const std::uint32_t pool : at) {
        if (pool >= pools) {
            throw std::invalid_argument("a block is in a pool that does not "
                                        "exist");
        }
    }
    const Control none;
    Divider divider(problem, none);
    return divider.cost_of(at, pools);
}

} // namespace openprimer
