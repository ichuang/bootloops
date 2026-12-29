// Included after the stock decoder's primitives, inside its private namespace.
// The split mirrors css_sector_split.py. Keep the original mechanism order:
// it fixes the grouping order, product rounding, and the PX1 correction IDs.
struct LinkedColumn {
    std::vector<int> dets;
    std::vector<uint64_t> label;
    std::vector<size_t> originals;
};

struct LinkedSector {
    int n_det = 0;
    int n_obs = 0;
    std::vector<int> local;
    std::vector<LinkedColumn> columns;
};

using LabelWords = std::vector<uint64_t>;
using SignatureTable = std::map<std::vector<int>, std::set<LabelWords>>;

inline bool label_nonzero(const LabelWords &label) {
    return std::any_of(label.begin(), label.end(), [](uint64_t w) { return w != 0; });
}

inline bool decomposable(const RawMechRec &m, const SignatureTable &sigs) {
    const int limit = (1 << (m.dets.size() - 1)) - 1;
    for (int mask = 0; mask < limit; ++mask) {
        std::vector<int> a{m.dets[0]}, b;
        for (size_t k = 1; k < m.dets.size(); ++k)
            ((mask >> (k - 1)) & 1 ? a : b).push_back(m.dets[k]);
        auto ia = sigs.find(a), ib = sigs.find(b);
        if (ia == sigs.end() || ib == sigs.end()) continue;
        for (auto label : ia->second) {
            for (size_t w = 0; w < label.size(); ++w) label[w] ^= m.obs_dec[w];
            if (ib->second.count(label)) return true;
        }
    }
    return false;
}

class TwoPassSectorError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

inline std::pair<LinkedSector, LinkedSector> split_two_pass(
    const std::vector<RawMechRec> &raw, int nd, int no) {
    SignatureTable sigs;
    for (const auto &m : raw) if (!m.dets.empty()) sigs[m.dets].insert(m.obs_dec);
    std::vector<int> parent(nd), rank(nd);
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int d) {
        while (d != parent[d]) { parent[d] = parent[parent[d]]; d = parent[d]; }
        return d;
    };
    auto join = [&](int a, int b) {
        a = root(a); b = root(b);
        if (a == b) return;
        if (rank[a] < rank[b]) std::swap(a,b);
        parent[b] = a;
        if (rank[a] == rank[b]) ++rank[a];
    };
    for (const auto &m : raw) {
        if (m.dets.size() < 2 || m.dets.size() > 6 || decomposable(m, sigs)) continue;
        for (int d : m.dets) join(m.dets.front(), d);
    }
    std::vector<int> sizes(nd), assignment(nd, -2);
    for (int d = 0; d < nd; ++d) ++sizes[root(d)];
    std::set<int> big, obs_big;
    for (int d = 0; d < nd; ++d) if (sizes[d] > 1) big.insert(d);
    auto common_root = [&](const std::vector<int> &ds) {
        if (ds.empty()) return -1;
        int r = root(ds[0]);
        for (int d : ds) if (root(d) != r) return -1;
        return r;
    };
    if (big.size() >= 2 && std::count(sizes.begin(), sizes.end(), 1)) {
        for (const auto &m : raw) {
            int r = common_root(m.dets);
            if (big.count(r) && label_nonzero(m.obs_dec)) obs_big.insert(r);
        }
        std::vector<int> nonobs;
        for (int r : big) if (!obs_big.count(r)) nonobs.push_back(r);
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto &m : raw) {
                if (m.dets.size() < 2) continue;
                if (pass && (nonobs.size() != 1 || !label_nonzero(m.obs_dec))) continue;
                int singleton = -1;
                std::vector<int> rest;
                for (int d : m.dets) {
                    if (sizes[root(d)] == 1 && (!pass || assignment[d] == -2)) {
                        if (singleton >= 0) { singleton = -1; break; }
                        singleton = d;
                    } else rest.push_back(d);
                }
                if (singleton < 0) continue;
                int r = common_root(rest);
                if (!big.count(r)) continue;
                auto it = sigs.find(rest);
                if (!pass && it == sigs.end()) {
                    int &old = assignment[singleton];
                    old = (old == -2 || old == r) ? r : -1;
                } else if (pass && obs_big.count(r) && it != sigs.end() && it->second.count(m.obs_dec))
                    assignment[singleton] = nonobs[0];
            }
        }
        bool changed;
        do {
            changed = false;
            for (const auto &m : raw) {
                if (m.dets.size() != 2 || label_nonzero(m.obs_dec)) continue;
                int a = m.dets[0], b = m.dets[1];
                if (sizes[root(a)] != 1 || sizes[root(b)] != 1) continue;
                if (assignment[a] >= 0 && assignment[b] == -2) { assignment[b] = assignment[a]; changed = true; }
                else if (assignment[b] >= 0 && assignment[a] == -2) { assignment[a] = assignment[b]; changed = true; }
            }
        } while (changed);
        std::map<int,std::set<int>> remaining;
        for (const auto &m : raw) {
            if (m.dets.size() < 2 || label_nonzero(m.obs_dec)) continue;
            for (int d : m.dets) if (sizes[root(d)] == 1 && assignment[d] == -2) {
                std::vector<int> rest;
                for (int v : m.dets) if (v != d) rest.push_back(v);
                int r = common_root(rest);
                if (big.count(r)) remaining[d].insert(r);
            }
        }
        for (const auto &p : remaining) if (p.second.size() == 1) assignment[p.first] = *p.second.begin();
        for (int d = 0; d < nd; ++d) if (assignment[d] >= 0) join(d, assignment[d]);
    }

    std::set<int> components, owners;
    for (int d = 0; d < nd; ++d) components.insert(root(d));
    for (const auto &m : raw) {
        if (!label_nonzero(m.obs_dec)) continue;
        if (m.dets.empty()) throw TwoPassSectorError("two-pass observable without detectors");
        int r = common_root(m.dets);
        if (r >= 0) owners.insert(r);
    }
    if (components.size() != 2 || owners.size() != 1)
        throw TwoPassSectorError("two-pass requires two CSS components and one observable-bearing component");
    int owner = *owners.begin();
    LinkedSector target, helper;
    target.n_obs = no; helper.n_obs = 1;
    target.local.assign(nd,-1); helper.local.assign(nd,-1);
    for (int d = 0; d < nd; ++d) {
        auto &sector = root(d) == owner ? target : helper;
        sector.local[d] = sector.n_det++;
    }
    using Key = std::pair<std::vector<int>,LabelWords>;
    std::map<Key,size_t> tg, hg;
    auto append = [](LinkedSector &sec, std::map<Key,size_t> &index, const std::vector<int> &ds,
                     const LabelWords &obs, size_t id) {
        if (ds.empty()) return;
        auto p = index.emplace(Key(ds,obs), sec.columns.size());
        if (p.second) sec.columns.push_back({ds,obs,{}});
        sec.columns[p.first->second].originals.push_back(id);
    };
    LabelWords zero(std::max(1, (no+63)/64));
    for (size_t i = 0; i < raw.size(); ++i) {
        const auto &m = raw[i];
        std::vector<int> a,b,la,lb;
        for (int d : m.dets) {
            if (target.local[d] >= 0) { a.push_back(d); la.push_back(target.local[d]); }
            else { b.push_back(d); lb.push_back(helper.local[d]); }
        }
        if (!a.empty() && !b.empty()) {
            auto ia = sigs.find(a), ib = sigs.find(b);
            if (ia == sigs.end() || !ia->second.count(m.obs_dec) || ib == sigs.end() || !ib->second.count(zero))
                throw TwoPassSectorError("two-pass mixed mechanism lacks pure CSS lifts");
        }
        if (a.empty() && label_nonzero(m.obs_dec)) throw TwoPassSectorError("two-pass label lacks target");
        append(target,tg,la,m.obs_dec,i);
        append(helper,hg,lb,LabelWords{0},i);
    }
    return {std::move(target),std::move(helper)};
}

inline bool px1_window_trigger(const SolverOptions &o, const SolverWorkspace &w) {
    return o.hybrid_window_trigger == 1 || o.hybrid_force_all || !w.last_bp_conv ||
           w.last_s2_used || w.last_s2c_fired ||
           (o.hybrid_window_trigger == 2 && w.last_legs_used >= o.hybrid_window_legs_thresh);
}

struct RGShot {
    int window_stage = 0, window = 0, proposer = 0, fallback = 0, helper_invalid = 0, target_invalid = 0;
    int half = 0, complemented = 0, helper_selected = 0;
    int helper_half = 0, helper_complemented = 0;
    const char *trial_status = nullptr;
    LabelWords trial_prediction;
    int trial_offered = 0, trial_selected = 0;
    bool graph_reused = false;
};

inline bool valid_correction(const SparseDem &dem, const std::vector<int> &ids,
                             std::vector<uint8_t> residual, const LabelWords &pred) {
    LabelWords label(pred.size(), 0);
    for (int id : ids) {
        if (id < 0 || id >= dem.n_mechs) return false;
        for (size_t k = dem.v_ptr[id]; k < dem.v_ptr[id+1]; ++k) residual[dem.v_checks[k]] ^= 1;
        for (size_t w = 0; w < pred.size(); ++w) label[w] ^= dem.obs_words[id*pred.size()+w];
    }
    return label == pred && std::none_of(residual.begin(),residual.end(),[](uint8_t x){ return x != 0; });
}

struct TwoPassWitness {
    std::vector<int> helper_groups, target_groups;
    bool helper_valid = false, target_valid = false;
    bool helper_capped = false, reused_graph = false;
};

struct SectorAnswer {
    LabelWords label;
    std::vector<uint8_t> selected;  // Uncomplemented, in linked group order (helper only).
    bool valid = false;
};

// Equivalent to reading the synthetic no-projection card in A5. Rows dropped by
// the dense guard lose the lookup between filtered and linked correction IDs.
class SectorPass {
    const LinkedSector &sector;
    MechStore ms;
    SparseDem dem;
    std::vector<SubProblem> components;
    MwpmGraph graph;
    bool mwpm = false;
    std::vector<int> groups;
    std::vector<int> group_mech, mech_component, mech_local;
    std::vector<uint8_t> shared_mech;
    std::vector<double> cached_priors;
    std::vector<uint8_t> det_offset, flips;
    LabelWords label_offset;
    int half = 0, complemented = 0;

    static double usable_prior(double p) {
        if (p == 0.5) return std::nextafter(0.5, 0.0);
        return p > 0.5 ? 1-p : p;
    }

public:
    SectorPass(const LinkedSector &sec, const std::vector<double> &priors, const SolverOptions &opts, bool reusable = false)
        : sector(sec), det_offset(sec.n_det), flips(priors.size()), label_offset(std::max(1,(sec.n_obs+63)/64)) {
        ms.n_det = sec.n_det;
        ms.n_obs = sec.n_obs;
        ms.n_obs_words = static_cast<int>(label_offset.size());
        ms.v_ptr.push_back(0);
        ms.init_table(std::max<size_t>(1024,priors.size()*2));
        if (reusable) {
            cached_priors = priors;
            group_mech.assign(priors.size(), -1);
        }
        for (size_t i = 0; i < priors.size(); ++i) {
            double p = priors[i];
            if (!std::isfinite(p)) throw std::runtime_error("non-finite two-pass grouped prior");
            const auto &col = sec.columns[i];
            if (p > 0.5) {
                ++complemented;
                flips[i] = 1;
                p = 1-p;
                for (int d : col.dets) det_offset[d] ^= 1;
                for (size_t w = 0; w < label_offset.size(); ++w) label_offset[w] ^= col.label[w];
            }
            if (p == 0.5) { ++half; p = std::nextafter(0.5,0.0); }
            if (p <= 0) continue;
            const int id = ms.upsert_map(col.dets,p,col.label.data());
            if (id == static_cast<int>(groups.size())) {
                groups.push_back(static_cast<int>(i));
                if (reusable) shared_mech.push_back(false);
            } else {
                if (reusable) shared_mech[id] = true;
                const auto *label = ms.obs_words.data() + static_cast<size_t>(id)*ms.n_obs_words;
                if (std::equal(col.label.begin(), col.label.end(), label))
                    groups[id] = static_cast<int>(i);
            }
            if (reusable) group_mech[i] = id;
        }
        std::vector<uint8_t> dense;
        int dropped;
        dem = build_filtered_dem(ms,opts.dense_row_limit,dense,dropped);
        if (dropped) throw std::runtime_error("two-pass correction mapping unsupported after dense-row filtering");
        mwpm = dem.n_mechs && dem.max_mech_deg <= 2;
        if (mwpm) graph = build_pure_mwpm_graph(dem,true);
        else components = build_connected_components(dem);
        if (reusable && !mwpm) {
            mech_component.resize(ms.n_mechs);
            mech_local.resize(ms.n_mechs);
            for (size_t ci = 0; ci < components.size(); ++ci) {
                const auto &sp = components[ci];
                for (int v = 0; v < sp.n_v; ++v) {
                    mech_component[sp.global_mechs[v]] = static_cast<int>(ci);
                    mech_local[sp.global_mechs[v]] = v;
                }
            }
        }
    }

    bool update_priors(const std::vector<double> &priors, const std::vector<int> &dirty) {
        // Keep the original graph, rank cache and MAP order when support and
        // the set of competing labels are unchanged. A rebuild handles the
        // cases where these conditions do not hold.
        for (int i : dirty) {
            const double p = priors[i];
            if (!std::isfinite(p)) return false;
            if (p == cached_priors[i]) continue;
            const int id = group_mech[i];
            if ((usable_prior(p) > 0) != (id >= 0)) return false;
            if (id >= 0 && (mwpm || shared_mech[id])) return false;
        }
        for (int i : dirty) {
            const double p = priors[i], prev = cached_priors[i];
            if (p == prev) continue;
            cached_priors[i] = p;
            half += (p == 0.5) - (prev == 0.5);
            complemented += (p > 0.5) - (prev > 0.5);
            if ((p > 0.5) != (prev > 0.5)) {
                flips[i] ^= 1;
                const auto &col = sector.columns[i];
                for (int d : col.dets) det_offset[d] ^= 1;
                for (size_t w = 0; w < label_offset.size(); ++w) label_offset[w] ^= col.label[w];
            }
            const int id = group_mech[i];
            if (id < 0) continue;
            const double exact = usable_prior(p);
            const double pc = std::min(0.4999999, std::max(1e-15, exact));
            const double llr = std::log((1.0 - pc) / pc);
            ms.probs[id] = dem.probs[id] = exact;
            dem.llrs[id] = static_cast<float>(llr);
            dem.w_int[id] = std::max<int64_t>(1, std::llround(1000000.0 * llr));
            auto &sp = components[mech_component[id]];
            const int v = mech_local[id];
            sp.exact_probs[v] = exact;
            sp.llrs[v] = dem.llrs[id];
            sp.w_int[v] = dem.w_int[id];
        }
        return true;
    }

    SectorAnswer run(const std::vector<int> &syndrome, const SolverOptions &opts, bool helper,
                     RGShot &trace, std::vector<int> *witness = nullptr, bool *capped = nullptr) const {
        SolverWorkspace wb;
        std::vector<uint8_t> syn = det_offset;
        for (int d : syndrome) if (sector.local[d] >= 0) syn[sector.local[d]] ^= 1;
        std::vector<int> lit, ids;
        for (int d = 0; d < ms.n_det; ++d) if (syn[d]) lit.push_back(d);
        SectorAnswer answer;
        answer.label.assign(label_offset.size(),0);
        if (!lit.empty()) {
            int hit = ms.find_mech(lit.data(),lit.size(),hash_ints(lit.data(),lit.size()));
            if (hit >= 0) ids.push_back(hit);
            else if (mwpm) decode_shot_mwpm(graph,lit,wb,answer.label,&ids);
            else {
                for (const auto &sp : components) {
                    wb.local_syn.clear();
                    for (int d : sp.global_dets) wb.local_syn.push_back(syn[d]);
                    if (std::none_of(wb.local_syn.begin(),wb.local_syn.end(),[](uint8_t v){return v != 0;})) continue;
                    const bool solved = solve_component_telescope(sp,wb.local_syn,opts,wb);
                    if (capped && !wb.last_bp_conv && wb.last_legs_used + 1 >= opts.n_legs) {
                        *capped = true;
                        return answer;
                    }
                    if (!solved) continue;
                    if (opts.hybrid_window > 0 && px1_window_trigger(opts,wb)) {
                        ++trace.window_stage;
                        run_windowed_tesseract_stage(sp,dem,ms.n_obs,ms.n_obs_words,wb.local_syn,opts,wb);
                    }
                    for (int v = 0; v < sp.n_v; ++v) if (wb.best_e[v]) ids.push_back(sp.global_mechs[v]);
                }
            }
            if (hit >= 0 || !mwpm) for (int id : ids) {
                const uint64_t *label = dem.obs_words.data() + static_cast<size_t>(id)*ms.n_obs_words;
                for (int w = 0; w < ms.n_obs_words; ++w) answer.label[w] ^= label[w];
            }
        }
        answer.valid = valid_correction(dem,ids,syn,answer.label);
        for (size_t w = 0; w < label_offset.size(); ++w) answer.label[w] ^= label_offset[w];
        trace.window += wb.stat_hy_w_calls;
        if (helper || witness) {
            answer.selected = flips;
            for (int id : ids) answer.selected[groups[id]] ^= 1;
            if (witness) {
                for (size_t g = 0; g < answer.selected.size(); ++g)
                    if (answer.selected[g]) witness->push_back(static_cast<int>(g));
            }
        }
        if (helper) {
            trace.helper_selected = std::count(answer.selected.begin(),answer.selected.end(),1);
            trace.helper_half = half;
            trace.helper_complemented = complemented;
        } else {
            trace.half = half;
            trace.complemented = complemented;
        }
        return answer;
    }
};

class TwoPassPx1 {
    std::pair<LinkedSector,LinkedSector> sectors;
    std::unique_ptr<SectorPass> helper;
    // Conditional mechanism probabilities for even / odd helper parity.
    std::vector<std::pair<double,double>> conditional;
    std::vector<int> helper_of;
    std::vector<std::vector<int>> target_by_helper;
    std::vector<int> prev_selected;
    std::vector<double> target_priors;
    std::unique_ptr<SectorPass> target_cache;

    bool linked_helper_valid(const std::vector<int> &syndrome, const std::vector<uint8_t> &selected) const {
        const auto &sector = sectors.second;
        if (selected.size() != sector.columns.size()) return false;
        std::vector<uint8_t> residual(sector.n_det);
        for (int d : syndrome) if (sector.local[d] >= 0) residual[sector.local[d]] ^= 1;
        for (size_t i = 0; i < selected.size(); ++i) {
            if (selected[i] > 1) return false;
            if (selected[i]) for (int d : sector.columns[i].dets) residual[d] ^= 1;
        }
        return std::none_of(residual.begin(), residual.end(), [](uint8_t bit) { return bit != 0; });
    }

    double target_prior(size_t i, const std::vector<uint8_t> &selected) const {
        double product = 1;
        for (size_t j : sectors.first.columns[i].originals) {
            const int g = helper_of[j];
            const double p = g >= 0 && !selected.empty() && selected[g] ?
                conditional[j].second : conditional[j].first;
            product *= 1-2*p;
        }
        return (1-product)/2;
    }

public:
    TwoPassPx1(const std::vector<RawMechRec> &raw,int nd,int no,const SolverOptions &opts)
        : sectors(split_two_pass(raw,nd,no)), conditional(raw.size()), helper_of(raw.size(),-1) {
        if (opts.hybrid_enable) throw std::runtime_error("two-pass requires the PX1 telescope/window configuration");
        for (size_t j = 0; j < raw.size(); ++j) conditional[j] = {raw[j].p,raw[j].p};
        std::vector<double> helper_priors;
        for (const auto &col : sectors.second.columns) {
            int g = static_cast<int>(helper_priors.size());
            double product = 1, nonzero_product = 1;
            int zeros = 0;
            for (size_t j : col.originals) {
                double f = 1-2*raw[j].p;
                product *= f;
                if (f == 0) ++zeros;
                else nonzero_product *= f;
            }
            double q = (1-product)/2;
            helper_priors.push_back(q);
            for (size_t j : col.originals) {
                double p = raw[j].p, f = 1-2*p;
                // Reproduce A5's left-to-right product and division where defined.
                // An exact-half member has zero factor; omit it explicitly.
                double remaining = f != 0 ? product/f : (zeros == 1 ? nonzero_product : 0);
                double other = (1-remaining)/2;
                conditional[j].first = q == 1 ? 0 : p*other/(1-q);
                conditional[j].second = q == 0 ? 0 : p*(1-other)/q;
                helper_of[j] = g;
            }
        }
        helper = std::make_unique<SectorPass>(sectors.second,helper_priors,opts);
    }

    const LinkedSector &target_sector() const { return sectors.first; }
    const LinkedSector &helper_sector() const { return sectors.second; }

    bool run(const std::vector<int> &syndrome, const SolverOptions &opts, RGShot &trace,
             LabelWords &out, TwoPassWitness *witness = nullptr) const {
        auto h = helper->run(syndrome, opts, true, trace, witness ? &witness->helper_groups : nullptr);
        if (witness) witness->helper_valid = h.valid;
        if (!h.valid) {
            trace.helper_invalid = trace.fallback = 1;
            return false;
        }
        std::vector<double> tp;
        tp.reserve(sectors.first.columns.size());
        for (const auto &col : sectors.first.columns) {
            double product = 1;
            for (size_t j : col.originals) {
                int g = helper_of[j];
                double p = g >= 0 && h.selected[g] ? conditional[j].second : conditional[j].first;
                product *= 1-2*p;
            }
            tp.push_back((1-product)/2);
        }
        auto a = SectorPass(sectors.first, tp, opts).run(
            syndrome, opts, false, trace, witness ? &witness->target_groups : nullptr);
        trace.target_invalid = !a.valid;
        if (witness) witness->target_valid = a.valid;
        out = std::move(a.label);
        return true;
    }

    bool run_incremental(const std::vector<int> &syndrome, const SolverOptions &opts, RGShot &trace,
                         LabelWords &out, TwoPassWitness *witness, int helper_legs, bool &capped) {
        std::vector<int> selected;
        SolverOptions helper_opts = opts;
        const bool cap_main_legs = helper_legs > 0 && helper_legs <= opts.n_legs;
        if (helper_legs > 0) {
            helper_opts.n_legs = std::min(helper_legs, opts.n_legs);
            helper_opts.rescue_legs = std::min(opts.rescue_legs, helper_legs - helper_opts.n_legs);
            helper_opts.stop_at_leg_cap = cap_main_legs;
        }
        auto h = helper->run(syndrome, helper_opts, true, trace, &selected, cap_main_legs ? &capped : nullptr);
        const bool valid = h.valid && linked_helper_valid(syndrome, h.selected);
        if (witness) {
            witness->helper_groups = selected;
            witness->helper_valid = valid;
            witness->helper_capped = capped;
        }
        if (!valid) {
            trace.fallback = 1;
            trace.helper_invalid = !capped;
            return false;
        }

        bool reused = false;
        const size_t nt = sectors.first.columns.size();
        if (!target_cache) {
            target_by_helper.resize(sectors.second.columns.size());
            for (size_t i = 0; i < nt; ++i) {
                for (size_t j : sectors.first.columns[i].originals) {
                    const int g = helper_of[j];
                    if (g >= 0) {
                        auto &targets = target_by_helper[g];
                        if (targets.empty() || targets.back() != static_cast<int>(i))
                            targets.push_back(static_cast<int>(i));
                    }
                }
                target_priors.push_back(target_prior(i, h.selected));
            }
        } else {
            std::vector<int> changed, dirty;
            std::set_symmetric_difference(selected.begin(), selected.end(), prev_selected.begin(),
                                          prev_selected.end(), std::back_inserter(changed));
            for (int g : changed) {
                const auto &targets = target_by_helper[g];
                dirty.insert(dirty.end(), targets.begin(), targets.end());
            }
            std::sort(dirty.begin(), dirty.end());
            dirty.erase(std::unique(dirty.begin(), dirty.end()), dirty.end());
            for (int i : dirty) target_priors[i] = target_prior(i, h.selected);
            reused = target_cache->update_priors(target_priors, dirty);
        }
        if (!reused) target_cache = std::make_unique<SectorPass>(sectors.first, target_priors, opts, true);
        trace.graph_reused = reused;
        prev_selected = std::move(selected);
        auto a = target_cache->run(syndrome, opts, false, trace, witness ? &witness->target_groups : nullptr);
        trace.target_invalid = !a.valid;
        if (witness) {
            witness->target_valid = a.valid;
            witness->reused_graph = reused;
        }
        out = std::move(a.label);
        return true;
    }
};

// Verify a full witness using one original pure mechanism per selected
// sector group, then map it to the exact columns used by unchanged arb3.
class TwoPassArbiterLift {
    struct Lift {
        std::vector<int> full_dets;
        LabelWords full_label;
        int active_id = -1;  // -1 denotes an empty projection.
        bool available = false;
    };
    std::vector<Lift> target, helper;
    int n_det;

public:
    TwoPassArbiterLift(const TwoPassPx1 &decoder, const std::vector<RawMechRec> &original,
                const SparseDem &active, const std::vector<int> &orig_to_proj, bool projected)
        : n_det(static_cast<int>(orig_to_proj.size())) {
        using Key = std::pair<std::vector<int>, LabelWords>;
        std::map<Key, int> active_ids;
        for (int id = 0; id < active.n_mechs; ++id) {
            const auto checks = active.v_checks.begin();
            const auto obs = active.obs_words.begin() + static_cast<size_t>(id) * active.n_obs_words;
            active_ids.emplace(Key({checks + active.v_ptr[id], checks + active.v_ptr[id + 1]},
                                   {obs, obs + active.n_obs_words}), id);
        }

        auto find_lifts = [&](const LinkedSector &sector, bool is_helper) {
            std::vector<Lift> lifts;
            lifts.reserve(sector.columns.size());
            for (const auto &col : sector.columns) {
                Lift lift;
                double best_probability = 0;
                for (size_t id : col.originals) {
                    const auto &m = original[id];
                    if (m.dets.size() != col.dets.size() || m.p <= best_probability) continue;
                    lift.full_dets = m.dets;
                    lift.full_label = m.obs_dec;
                    best_probability = m.p;
                }
                if (best_probability > 0) {
                    Key key;
                    for (int d : lift.full_dets) {
                        int a = projected ? orig_to_proj[d] : d;
                        if (a >= 0) key.first.push_back(a);
                    }
                    key.second = is_helper ? LabelWords(active.n_obs_words, 0) : col.label;
                    if (key.first.empty()) {
                        lift.available = !label_nonzero(key.second);
                    } else {
                        auto it = active_ids.find(key);
                        if (it != active_ids.end()) {
                            lift.active_id = it->second;
                            lift.available = true;
                        }
                    }
                }
                lifts.push_back(std::move(lift));
            }
            return lifts;
        };
        target = find_lifts(decoder.target_sector(), false);
        helper = find_lifts(decoder.helper_sector(), true);
    }

    // Status is recorded once per shot; offered/accepted are arbiter component counts.
    const char *run(const TwoPassPx1 &decoder, const SolverOptions &opts, const SparseDem &active,
                    const std::vector<int> &syndrome, const std::vector<uint8_t> &active_syn,
                    RGShot &trace, std::vector<uint8_t> &candidate) const {
        LabelWords prediction;
        TwoPassWitness witness;
        if (!decoder.run(syndrome, opts, trace, prediction, &witness))
            return "helper_invalid";
        if (trace.target_invalid) return "target_invalid";

        std::vector<uint8_t> full_residual(n_det, 0);
        for (int d : syndrome) full_residual[d] ^= 1;
        LabelWords full_label(prediction.size(), 0);
        std::vector<int> active_ids;
        auto apply_lifts = [&](const std::vector<Lift> &lifts, const std::vector<int> &groups) {
            for (int i : groups) {
                const auto &lift = lifts[i];
                if (!lift.available) return false;
                for (int d : lift.full_dets) full_residual[d] ^= 1;
                for (size_t w = 0; w < full_label.size(); ++w) full_label[w] ^= lift.full_label[w];
                if (lift.active_id >= 0) active_ids.push_back(lift.active_id);
            }
            return true;
        };
        if (!apply_lifts(target, witness.target_groups) || !apply_lifts(helper, witness.helper_groups))
            return "missing_lift";
        if (full_label != prediction ||
            std::any_of(full_residual.begin(), full_residual.end(), [](uint8_t x) { return x != 0; }))
            return "full_invalid";
        if (!valid_correction(active, active_ids, active_syn, prediction))
            return "active_invalid";
        candidate.assign(active.n_mechs, 0);
        for (int id : active_ids) candidate[id] ^= 1;
        trace.trial_prediction = std::move(prediction);
        return "verified";
    }
};
