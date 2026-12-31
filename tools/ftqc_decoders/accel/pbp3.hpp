// Included inside the hybrid decoder's private namespace, after px1_two_pass.hpp.
// A negative count means no proposal (-1) or a backend failure (-2).
using Pbp3FrontierCallback = int (*)(const int *, size_t, const int64_t *, size_t, int *, uint64_t *);

struct Pbp3Options {
    enum class Cost { Off, Target, Joint };
    bool tier1 = true, tier3 = true, stats = false;
    int easy_legs = -1, easy_classes = -1, easy_weight = -1;
    int helper_legs = 0, frontier_max_dets = 1605, margin = 0;
    Cost cost = Cost::Off;
    std::string trace_path;

    static int number(const char *name, int fallback, int minimum, int maximum) {
        const char *value = std::getenv(name);
        if (!value || !*value) return fallback;
        char *end = nullptr;
        const auto n = std::strtoll(value, &end, 10);
        if (*end || n < minimum || n > maximum)
            throw std::runtime_error(std::string("invalid ") + name);
        return static_cast<int>(n);
    }

    static Pbp3Options from_env() {
        Pbp3Options o;
        const int max = std::numeric_limits<int>::max();
        o.tier1 = number("UHR_PBP3_TIER1", 1, 0, 1);
        o.tier3 = number("UHR_PBP3_TIER3", 1, 0, 1);
        o.stats = number("UHR_PBP3_STATS", 0, 0, 1);
        o.easy_legs = number("UHR_PBP3_EASY_LEGS", -1, -1, max);
        o.easy_classes = number("UHR_PBP3_EASY_CLASSES", -1, -1, max);
        o.easy_weight = number("UHR_PBP3_EASY_FINAL_WEIGHT", -1, -1, max);
        o.helper_legs = number("UHR_PBP3_HELPER_LEGS", 0, 0, max);
        o.frontier_max_dets = number("UHR_PBP3_FRONTIER_MAX_DETS", 1605, 0, max);
        o.margin = number("UHR_PBP3_COST_MARGIN", 0, 0, max);
        if (const char *value = std::getenv("UHR_PBP3_COST")) {
            const std::string mode(value);
            if (mode == "target") o.cost = Cost::Target;
            else if (mode == "joint") o.cost = Cost::Joint;
            else if (mode != "off") throw std::runtime_error("UHR_PBP3_COST must be off, target or joint");
        }
        if (const char *value = std::getenv("UHR_PBP3_TRACE_PATH")) o.trace_path = value;
        return o;
    }
};

struct Pbp3Features {
    int legs = 0, classes = 0, unsatisfied = 0, final_weight = 0;

    void update(const SolverWorkspace &wb) {
        legs = std::max(legs, wb.last_legs_used);
        classes = std::max(classes, static_cast<int>(wb.pbp3_classes.size()));
        unsatisfied = std::max(unsatisfied, wb.pbp3_min_unsat);
    }

    bool easy(const Pbp3Options &o) const {
        return (o.easy_legs >= 0 || o.easy_classes >= 0 || o.easy_weight >= 0) &&
               (o.easy_legs < 0 || legs <= o.easy_legs) &&
               (o.easy_classes < 0 || classes <= o.easy_classes) &&
               (o.easy_weight < 0 || final_weight <= o.easy_weight);
    }
};

struct Pbp3CorrectionView {
    const std::vector<size_t> &ptr;
    const std::vector<int> &dets;
    const LabelWords &labels;
    const std::vector<int> *local_to_original = nullptr;
    const std::vector<int> *original_to_local = nullptr;
};

struct Pbp3ProposerView {
    const SparseDem &dem;
    const std::vector<SubProblem> &components;
    const std::vector<int> *local_to_original;
    const std::vector<int> *original_to_local;
};

struct Pbp3Candidate {
    LabelWords label;
    std::optional<std::vector<int>> groups, joint;
    std::optional<int64_t> target_cost, joint_cost;

    const std::optional<int64_t> &cost(Pbp3Options::Cost mode) const {
        return mode == Pbp3Options::Cost::Joint ? joint_cost : target_cost;
    }
};

inline void pbp3_toggle(std::set<int> &bits, int index) {
    const auto it = bits.insert(index);
    if (!it.second) bits.erase(it.first);
}

inline int64_t pbp3_log_odds(double p) {
    const double bounded = std::clamp(p, 1e-15, 1.0 - 1e-15);
    return std::llround(1000000.0 * std::log((1.0 - bounded) / bounded));
}

class Pbp3 {
    using GroupKey = std::pair<std::vector<int>, LabelWords>;
    struct MixedLift { int helper, mechanism; };

    const Pbp3Options cfg;
    const int obs_words;
    Pbp3FrontierCallback frontier = nullptr;
    std::vector<int64_t> frontier_weights;
    uint64_t frontier_count = 0, frontier_invalid_count = 0;
    std::unique_ptr<TwoPassPx1> two_pass;
    std::vector<RawMechRec> original;
    std::map<GroupKey, int> target_ids;
    std::vector<double> stock_priors;
    std::vector<int> pure_target, pure_helper, deterministic;
    std::vector<std::vector<MixedLift>> mixed;
    std::ofstream trace;
    uint64_t shots = 0, easy_count = 0, tier1_count = 0, agree_count = 0, tier2_count = 0,
             decisive_count = 0, tier3_count = 0, helper_invalid = 0, helper_capped = 0,
             target_invalid = 0, reused_graph = 0, chosen_two_pass = 0;

    const LinkedSector &target() const { return two_pass->target_sector(); }
    const LinkedSector &helper() const { return two_pass->helper_sector(); }

    static int residual_weight(const std::vector<int> &syndrome, const std::vector<int> &ids,
                               const Pbp3CorrectionView &view) {
        std::set<int> residual;
        for (int d : syndrome) {
            if (view.original_to_local) d = (*view.original_to_local)[d];
            if (d >= 0) residual.insert(d);
        }
        for (int id : ids) {
            for (size_t k = view.ptr[id]; k < view.ptr[id+1]; ++k)
                pbp3_toggle(residual, view.dets[k]);
        }
        return static_cast<int>(residual.size());
    }

    std::optional<std::vector<int>> target_groups(const std::vector<int> &ids,
                                                  const Pbp3CorrectionView &view) const {
        std::set<int> selected;
        for (int id : ids) {
            std::vector<int> ds;
            for (size_t k = view.ptr[id]; k < view.ptr[id+1]; ++k) {
                int d = view.dets[k];
                if (view.local_to_original) d = (*view.local_to_original)[d];
                const int t = target().local[d];
                if (t >= 0) ds.push_back(t);
            }
            const auto start = view.labels.begin() + static_cast<size_t>(id) * obs_words;
            LabelWords label(start, start + obs_words);
            if (ds.empty() && !label_nonzero(label)) continue;
            const auto it = target_ids.find({std::move(ds), std::move(label)});
            if (it == target_ids.end()) return std::nullopt;
            pbp3_toggle(selected, it->second);
        }
        return std::vector<int>(selected.begin(), selected.end());
    }

    static bool sector_valid(const LinkedSector &sector, const std::vector<int> &syndrome,
                             const std::vector<int> &groups, const LabelWords &label) {
        std::set<int> residual;
        LabelWords actual(label.size(), 0);
        for (int d : syndrome) {
            if (sector.local[d] >= 0) residual.insert(sector.local[d]);
        }
        for (int g : groups) {
            const int *cd = sector.col_dets_data(static_cast<size_t>(g));
            const size_t cl = sector.col_dets_size(static_cast<size_t>(g));
            const uint64_t *clab = sector.col_label_data(static_cast<size_t>(g));
            for (size_t k = 0; k < cl; ++k) pbp3_toggle(residual, cd[k]);
            for (size_t w = 0; w < label.size(); ++w) actual[w] ^= clab[w];
        }
        return residual.empty() && actual == label;
    }
    void setup_costs() {
        const auto &tsec = target();
        const auto &hsec = helper();
        const size_t nt = tsec.col_count();
        const size_t nh = hsec.col_count();
        std::vector<int> target_of(original.size(), -1), helper_of(original.size(), -1);
        for (size_t t = 0; t < nt; ++t) {
            const int *cd = tsec.col_dets_data(t);
            const size_t cl = tsec.col_dets_size(t);
            const uint64_t *clab = tsec.col_label_data(t);
            target_ids.emplace(GroupKey{std::vector<int>(cd, cd + cl),
                                        LabelWords(clab, clab + tsec.n_obs_words)}, static_cast<int>(t));
            double product = 1;
            const size_t *orig = tsec.col_orig_data(t);
            const size_t norig = tsec.col_orig_size(t);
            for (size_t k = 0; k < norig; ++k) {
                const size_t j = orig[k];
                target_of[j] = static_cast<int>(t);
                product *= 1-2*original[j].p;
            }
            const double prior = (1-product)/2;
            stock_priors.push_back(prior);
            if (frontier)
                frontier_weights.push_back(std::max<int64_t>(1, std::llabs(pbp3_log_odds(prior))));
        }
        if (!trace.is_open() && cfg.cost != Pbp3Options::Cost::Joint) return;
        for (size_t h = 0; h < nh; ++h) {
            const size_t *orig = hsec.col_orig_data(h);
            const size_t norig = hsec.col_orig_size(h);
            for (size_t k = 0; k < norig; ++k) helper_of[orig[k]] = static_cast<int>(h);
        }
        pure_target.assign(nt, -1);
        pure_helper.assign(nh, -1);
        mixed.resize(nt);
        auto prefer = [&](int &best, int j) {
            if (best < 0 || original[j].p > original[best].p) best = j;
        };
        for (size_t j = 0; j < original.size(); ++j) {
            if (original[j].p <= 0) continue;
            if (original[j].p == 1) deterministic.push_back(static_cast<int>(j));
            const int t = target_of[j], h = helper_of[j];
            if (t >= 0 && h >= 0) mixed[t].push_back({h, static_cast<int>(j)});
            else if (t >= 0) prefer(pure_target[t], static_cast<int>(j));
            else if (h >= 0) prefer(pure_helper[h], static_cast<int>(j));
        }
    }

    void score_joint(Pbp3Candidate &candidate, const std::vector<int> &syndrome,
                     const std::vector<int> &helper_groups) const {
        if (pure_target.empty() || !candidate.groups) return;
        struct Pair { int t, h, id; int64_t saving; };
        std::vector<Pair> pairs;
        constexpr int64_t missing = 100000000;
        auto w = [&](int j) { return j < 0 ? missing : pbp3_log_odds(original[j].p); };
        const auto &targets = *candidate.groups;
        for (int t : targets) {
            for (const auto &link : mixed[t]) {
                if (!std::binary_search(helper_groups.begin(), helper_groups.end(), link.helper)) continue;
                const int64_t saving = w(pure_target[t]) + w(pure_helper[link.helper]) - w(link.mechanism);
                if (saving > 0) pairs.push_back({t, link.helper, link.mechanism, saving});
            }
        }
        std::sort(pairs.begin(), pairs.end(), [](const Pair &a, const Pair &b) {
            if (a.saving != b.saving) return a.saving > b.saving;
            return a.id < b.id;
        });
        std::set<int> unpaired_t(targets.begin(), targets.end());
        std::set<int> unpaired_h(helper_groups.begin(), helper_groups.end());
        std::vector<int> ids;
        for (const auto &pair : pairs) {
            if (!unpaired_t.count(pair.t) || !unpaired_h.count(pair.h)) continue;
            unpaired_t.erase(pair.t);
            unpaired_h.erase(pair.h);
            ids.push_back(pair.id);
        }
        for (int t : unpaired_t) {
            if (pure_target[t] < 0) return;
            ids.push_back(pure_target[t]);
        }
        for (int h : unpaired_h) {
            if (pure_helper[h] < 0) return;
            ids.push_back(pure_helper[h]);
        }
        std::sort(ids.begin(), ids.end());
        if (!std::includes(ids.begin(), ids.end(), deterministic.begin(), deterministic.end())) return;
        std::set<int> residual(syndrome.begin(), syndrome.end());
        LabelWords checked(obs_words, 0);
        int64_t cost = 0;
        for (int id : ids) {
            const auto &mech = original[id];
            for (int d : mech.dets) pbp3_toggle(residual, d);
            for (int i = 0; i < obs_words; ++i) checked[i] ^= mech.obs_dec[i];
            cost += w(id);
        }
        if (!residual.empty() || checked != candidate.label) return;
        candidate.joint = std::move(ids);
        candidate.joint_cost = cost;
    }

    void score(Pbp3Candidate &c, const std::vector<int> &syn, const TwoPassWitness &witness) const {
        if (!c.groups) return;
        if (!sector_valid(target(), syn, *c.groups, c.label)) {
            c.groups.reset();
            return;
        }
        int64_t total = 0;
        bool possible = true;
        for (int g : *c.groups) {
            if (stock_priors[g] <= 0) possible = false;
            total += pbp3_log_odds(stock_priors[g]);
        }
        if (possible) c.target_cost = total;
        if (witness.helper_valid) score_joint(c, syn, witness.helper_groups);
    }

    Pbp3Candidate propose(const Pbp3ProposerView &view, const std::vector<int> &syn,
                          const TwoPassWitness &witness, const SolverOptions &opts) const {
        if (view.components.empty()) return {};
        std::vector<uint8_t> active_syn(view.dem.n_dets);
        for (int d : syn) {
            if (view.original_to_local) d = (*view.original_to_local)[d];
            if (d >= 0) active_syn[d] = 1;
        }
        SolverWorkspace wb;
        std::vector<int> ids;
        Pbp3Candidate c;
        c.label.assign(obs_words, 0);
        for (const auto &sp : view.components) {
            std::vector<uint8_t> local_syn;
            local_syn.reserve(sp.n_c);
            for (int d : sp.global_dets) local_syn.push_back(active_syn[d]);
            if (std::none_of(local_syn.begin(), local_syn.end(), [](uint8_t bit) { return bit != 0; })) continue;
            if (!solve_component_telescope(sp, local_syn, opts, wb)) return {};
            for (int v = 0; v < sp.n_v; ++v) {
                if (!wb.best_e[v]) continue;
                const int id = sp.global_mechs[v];
                ids.push_back(id);
                const uint64_t *words = view.dem.obs_words.data() + static_cast<size_t>(id)*obs_words;
                for (int w = 0; w < obs_words; ++w) c.label[w] ^= words[w];
            }
        }
        if (!valid_correction(view.dem, ids, std::move(active_syn), c.label)) return {};
        c.groups = target_groups(ids, {view.dem.v_ptr, view.dem.v_checks, view.dem.obs_words,
                                       view.local_to_original, view.original_to_local});
        score(c, syn, witness);
        return c;
    }

    Pbp3Candidate propose_frontier(const std::vector<int> &syn, const TwoPassWitness &witness) {
        ++frontier_count;
        std::vector<int> selected(frontier_weights.size());
        uint64_t label = 0;
        const int n = frontier(syn.data(), syn.size(), frontier_weights.data(), frontier_weights.size(),
                               selected.data(), &label);
        if (n < -1) throw std::runtime_error("PBP3_FRONTIER_CALLBACK_FAILED");
        if (n < 0) return {};
        const bool shape_ok = static_cast<size_t>(n) <= selected.size();
        if (!shape_ok) {
            ++frontier_invalid_count;
            return {};
        }
        selected.resize(static_cast<size_t>(n));
        if (std::any_of(selected.begin(), selected.end(), [&](int i) {
                return i < 0 || static_cast<size_t>(i) >= frontier_weights.size();
            }) || !std::is_sorted(selected.begin(), selected.end()) ||
            std::adjacent_find(selected.begin(), selected.end()) != selected.end()) {
            ++frontier_invalid_count;
            return {};
        }
        Pbp3Candidate c;
        c.label = {label};
        c.groups = std::move(selected);
        score(c, syn, witness);
        if (!c.groups) {
            ++frontier_invalid_count;
            return {};
        }
        return c;
    }

    static void write_groups(std::ostream &out, const std::vector<int> &groups) {
        out << '[';
        bool first = true;
        for (int id : groups) {
            if (!first) out << ',';
            out << id;
            first = false;
        }
        out << ']';
    }

    static void write_groups(std::ostream &out, const std::optional<std::vector<int>> &groups) {
        if (groups) write_groups(out, *groups);
        else out << "null";
    }

    static void write_cost(std::ostream &out, const std::optional<int64_t> &cost) {
        if (cost) out << *cost;
        else out << "null";
    }

    static void write_label(std::ostream &out, const LabelWords &label) {
        if (label.empty()) out << "null";
        else out << '"' << format_hex_obs(label.data(), static_cast<int>(label.size())) << '"';
    }

    void write_trace(const Pbp3Features &f, const TwoPassWitness &w, const Pbp3Candidate &stock,
                     const Pbp3Candidate &conditioned, const Pbp3Candidate &bp, const Pbp3Candidate &tel,
                     const Pbp3Candidate &guided, const LabelWords &prediction, bool easy, bool tier2, bool tier3) {
        trace << "{\"shot\":" << shots << ",\"legs_max\":" << f.legs
              << ",\"component_class_count_max\":" << f.classes << ",\"unsatisfied_max\":" << f.unsatisfied
              << ",\"final_syndrome_weight\":" << f.final_weight << ",\"easy\":" << easy
              << ",\"tier1\":" << (cfg.tier1 && !easy) << ",\"tier2\":" << tier2 << ",\"tier3\":" << tier3
              << ",\"helper_valid\":" << w.helper_valid << ",\"helper_capped\":" << w.helper_capped
              << ",\"target_valid\":" << w.target_valid << ",\"reused_graph\":" << w.reused_graph
              << ",\"prediction_hex\":";
        write_label(trace, prediction);
        auto candidate = [&](const char *name, const Pbp3Candidate &c) {
            trace << ",\"" << name << "_hex\":";
            write_label(trace, c.label);
            trace << ",\"" << name << "_target_groups\":";
            write_groups(trace, c.groups);
            trace << ",\"" << name << "_joint_mechs\":";
            write_groups(trace, c.joint);
            trace << ",\"" << name << "_target_cost\":";
            write_cost(trace, c.target_cost);
            trace << ",\"" << name << "_joint_cost\":";
            write_cost(trace, c.joint_cost);
        };
        trace << ",\"helper_groups\":";
        if (w.helper_valid) write_groups(trace, w.helper_groups);
        else trace << "null";
        candidate("stock", stock);
        candidate("two_pass", conditioned);
        candidate("bposd", bp);
        candidate("telescope", tel);
        if (frontier) candidate("frontier", guided);
        trace << "}\n";
        if (!trace) throw std::runtime_error("could not write UHR_PBP3_TRACE_PATH");
    }

public:
    Pbp3(const Pbp3Options &config, std::vector<RawMechRec> &&raw, int nd, int no, const SolverOptions &opts,
         Pbp3FrontierCallback frontier_callback)
        : cfg(config), obs_words(std::max(1, (no+63)/64)), original(std::move(raw)) {
        if (cfg.tier1) {
            two_pass = std::make_unique<TwoPassPx1>(original, nd, no, opts);
            if (cfg.tier3 && nd > 0 && nd <= cfg.frontier_max_dets && nd <= 65536 && no > 0 && no <= 64 &&
                std::all_of(original.begin(), original.end(), [](const RawMechRec &m) { return m.p > 0 && m.p < 1; })) {
                if (!frontier_callback)
                    throw std::runtime_error("PBP3_FRONTIER_UNAVAILABLE: use the opt-in native Frontier library");
                frontier = frontier_callback;
            }
        }
        if (!cfg.trace_path.empty()) {
            trace.open(cfg.trace_path);
            if (!trace) throw std::runtime_error("cannot open UHR_PBP3_TRACE_PATH");
        }
        if (track_candidates()) setup_costs();
        if (!trace.is_open() && cfg.cost != Pbp3Options::Cost::Joint) std::vector<RawMechRec>().swap(original);
    }

    bool track_classes() const { return trace.is_open() || (cfg.tier1 && cfg.easy_classes >= 0); }

    bool track_corrections() const {
        return trace.is_open() || track_candidates() || (cfg.tier1 && cfg.easy_weight >= 0);
    }

    bool track_candidates() const {
        return two_pass && (trace.is_open() || cfg.cost != Pbp3Options::Cost::Off || cfg.tier3);
    }

    LabelWords run(const std::vector<int> &syn, const LabelWords &stock_label, const std::vector<int> &stock_ids,
                   const Pbp3CorrectionView &view, const Pbp3ProposerView &proposer,
                   const SolverOptions &opts, Pbp3Features f, RGShot &rg) {
        ++shots;
        if (trace.is_open() || cfg.easy_weight >= 0) f.final_weight = residual_weight(syn, stock_ids, view);
        Pbp3Candidate stock, conditioned, bp, tel, guided;
        stock.label = stock_label;
        const bool easy = cfg.tier1 && f.easy(cfg);
        easy_count += easy;
        TwoPassWitness witness;
        bool capped = false;
        bool tier2 = false, tier3 = false;
        const Pbp3Candidate *best = &stock;
        if (cfg.tier1 && !easy) {
            ++tier1_count;
            const bool ran = two_pass->run_incremental(syn, opts, rg, conditioned.label,
                                                      track_candidates() ? &witness : nullptr,
                                                      cfg.helper_legs, capped);
            helper_invalid += rg.helper_invalid;
            helper_capped += capped;
            target_invalid += rg.target_invalid;
            reused_graph += rg.graph_reused;
            if (ran && conditioned.label == stock.label) {
                ++agree_count;
            } else if (ran) {
                if (cfg.cost == Pbp3Options::Cost::Off && !cfg.tier3) best = &conditioned;
                else {
                    stock.groups = target_groups(stock_ids, view);
                    if (witness.target_valid) conditioned.groups = witness.target_groups;
                    score(stock, syn, witness);
                    score(conditioned, syn, witness);
                    if (cfg.cost != Pbp3Options::Cost::Off) {
                        tier2 = true;
                        ++tier2_count;
                        const auto &s = stock.cost(cfg.cost), &c = conditioned.cost(cfg.cost);
                        if (s && c && *s != *c && std::llabs(*s - *c) >= cfg.margin) {
                            ++decisive_count;
                            best = *s < *c ? &stock : &conditioned;
                        } else if (cfg.tier3) {
                            tier3 = true;
                        }
                    } else {
                        tier3 = cfg.tier3;
                    }
                    if (tier3) {
                        ++tier3_count;
                        if (frontier) {
                            guided = propose_frontier(syn, witness);
                        } else {
                            bp = propose(proposer, syn, witness, make_bposd_proposer_opts(opts));
                            tel = propose(proposer, syn, witness, make_tel_proposer_opts(opts.seed));
                        }
                        // A disabled tier 2 performs no early cost decision.
                        // The final pool still ranks the verified target witnesses.
                        const auto pool_cost = cfg.cost == Pbp3Options::Cost::Off ?
                            Pbp3Options::Cost::Target : cfg.cost;
                        for (const Pbp3Candidate *c : {&conditioned, &bp, &tel, &guided}) {
                            const auto &cost = c->cost(pool_cost), &current = best->cost(pool_cost);
                            if (cost && (!current || *cost < *current)) best = c;
                        }
                    }
                }
            }
        }
        if (trace.is_open()) {
            if (two_pass && !stock.groups) {
                stock.groups = target_groups(stock_ids, view);
                score(stock, syn, witness);
            }
            if (!conditioned.groups && witness.target_valid) {
                conditioned.groups = witness.target_groups;
                score(conditioned, syn, witness);
            }
            write_trace(f, witness, stock, conditioned, bp, tel, guided, best->label, easy, tier2, tier3);
        }
        chosen_two_pass += best == &conditioned;
        return best->label;
    }

    void print_stats(std::ostream &out) {
        if (trace.is_open()) {
            trace.flush();
            if (!trace) throw std::runtime_error("could not flush UHR_PBP3_TRACE_PATH");
        }
        if (!cfg.stats) return;
        out << "PBP3_STATS shots=" << shots << " easy=" << easy_count << " tier1=" << tier1_count
            << " agree=" << agree_count << " tier2=" << tier2_count << " decisive=" << decisive_count
            << " tier3=" << tier3_count << " frontier=" << frontier_count
            << " frontier_invalid=" << frontier_invalid_count << " helper_invalid=" << helper_invalid << " helper_capped=" << helper_capped
            << " target_invalid=" << target_invalid << " graph_reused=" << reused_graph
            << " chosen_two_pass=" << chosen_two_pass << '\n';
    }
};
