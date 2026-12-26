// Host-agnostic standalone C++17 CLI for BootLoops Proofreader (T3 / Claim C5).
// Reads a sparse-v1 DEM JSON, syndrome lines, and one or more candidate corrections
// per shot from ANY base decoder/proposer, runs ExactArbiter (zero IEEE-754 floats in
// arbitration; DEM prob->integer weight conversion uses long double once at load time
// or optional exact --weights-file integer table), and emits arbitrated observable hex,
// exact integer cost, and winning candidate index.
//
// Also provides --eval-model MODEL.json --vectors VECTORS.json for T4 C++ vs Python
// integer decision-tree parity verification.

#include "proofreader.hpp"

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

static std::string trim(const std::string &s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == 32 || s[a] == 9 || s[a] == 13 || s[a] == 10)) ++a;
    while (b > a && (s[b - 1] == 32 || s[b - 1] == 9 || s[b - 1] == 13 || s[b - 1] == 10)) --b;
    return s.substr(a, b - a);
}

static std::string format_obs_hex(const std::vector<uint64_t> &obs) {
    static const char *HEX = "0123456789abcdef";
    int top = static_cast<int>(obs.size()) - 1;
    while (top > 0 && obs[static_cast<size_t>(top)] == 0ULL) --top;
    if (top < 0 || (top == 0 && obs[0] == 0ULL)) return "0";
    std::string out;
    int started = 0;
    uint64_t hi = obs[static_cast<size_t>(top)];
    for (int sh = 60; sh >= 0; sh -= 4) {
        uint8_t nib = static_cast<uint8_t>((hi >> sh) & 0xFULL);
        if (nib || started) { out.push_back(HEX[nib]); started = 1; }
    }
    for (int w = top - 1; w >= 0; --w) {
        uint64_t v = obs[static_cast<size_t>(w)];
        for (int sh = 60; sh >= 0; sh -= 4) out.push_back(HEX[(v >> sh) & 0xFULL]);
    }
    return out;
}

static std::vector<int> parse_int_list_csv(const std::string &tok_raw) {
    std::string tok = trim(tok_raw);
    std::vector<int> out;
    if (tok.empty() || tok == "-" || tok == "none") return out;
    size_t pos = 0;
    while (pos < tok.size()) {
        size_t comma = tok.find(44, pos);
        std::string part = trim((comma == std::string::npos) ? tok.substr(pos) : tok.substr(pos, comma - pos));
        if (!part.empty()) {
            char *ep = nullptr;
            long v = std::strtol(part.c_str(), &ep, 10);
            if (ep != part.c_str() + part.size()) throw std::runtime_error("Invalid mech index: " + part);
            out.push_back(static_cast<int>(v));
        }
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    return out;
}

static std::vector<int> parse_syndrome_line(const std::string &line_raw, int n_det) {
    std::string line = trim(line_raw);
    std::vector<int> dets;
    if (line.empty() || line == "0") return dets;
    if (line.size() >= 2 && line[0] == 115 && line[1] == 58) {
        line = line.substr(2);
    }
    size_t pos = 0;
    while (pos < line.size()) {
        size_t comma = line.find(44, pos);
        std::string part = trim((comma == std::string::npos) ? line.substr(pos) : line.substr(pos, comma - pos));
        if (!part.empty()) {
            char *ep = nullptr;
            long d = std::strtol(part.c_str(), &ep, 10);
            if (ep != part.c_str() + part.size() || d < 0 || d >= n_det) {
                throw std::runtime_error("Detector index out of range: " + part);
            }
            dets.push_back(static_cast<int>(d));
        }
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    return dets;
}

// Parse sparse-v1 DEM JSON; optionally override integer weights from --weights-file
// so CLI stays 100% reproducible against ExactArbiterPy.
static bootloops_proofreader::ArbiterDem load_sparse_v1_dem(
    const std::string &dem_path,
    int64_t scale,
    const std::string &weights_file
) {
    std::ifstream fin(dem_path);
    if (!fin) throw std::runtime_error("Cannot open DEM file: " + dem_path);
    std::ostringstream oss;
    oss << fin.rdbuf();
    std::string txt = oss.str();

    auto find_int_field = [&](const char *key) -> int {
        std::string pat = std::string("\"") + key + "\"";
        size_t k = txt.find(pat);
        if (k == std::string::npos) throw std::runtime_error(std::string("DEM missing key: ") + key);
        k = txt.find(58, k + pat.size());
        if (k == std::string::npos) throw std::runtime_error("DEM malformed key colon");
        ++k;
        while (k < txt.size() && (txt[k] == 32 || txt[k] == 9)) ++k;
        char *ep = nullptr;
        long v = std::strtol(txt.c_str() + k, &ep, 10);
        if (ep == txt.c_str() + k) throw std::runtime_error(std::string("DEM invalid int for ") + key);
        return static_cast<int>(v);
    };

    int n_det = find_int_field("num_detectors");
    int n_obs = find_int_field("num_observables");
    int now = std::max(1, (n_obs + 63) / 64);

    size_t mk = txt.find("\"mechanisms\"");
    if (mk == std::string::npos) throw std::runtime_error("DEM missing mechanisms array");
    size_t p = txt.find(91, mk);
    if (p == std::string::npos) throw std::runtime_error("DEM malformed mechanisms array");
    ++p;

    auto ws = [&]() {
        while (p < txt.size() && (txt[p] == 32 || txt[p] == 9 || txt[p] == 10 || txt[p] == 13)) ++p;
    };
    auto parse_str_or_num = [&]() -> std::string {
        ws();
        if (p < txt.size() && txt[p] == 34) {
            ++p;
            size_t beg = p;
            while (p < txt.size() && txt[p] != 34) ++p;
            if (p >= txt.size()) throw std::runtime_error("DEM unterminated string");
            std::string s = txt.substr(beg, p - beg);
            ++p;
            return s;
        }
        size_t beg = p;
        while (p < txt.size() && txt[p] != 44 && txt[p] != 93 && txt[p] != 32 && txt[p] != 10 && txt[p] != 13) ++p;
        return txt.substr(beg, p - beg);
    };

    bootloops_proofreader::ArbiterDem ad;
    ad.n_c = n_det;
    ad.n_obs = n_obs;
    ad.now = now;
    ad.v_ptr.push_back(0);
    int n_v = 0;

    while (true) {
        ws();
        if (p >= txt.size()) throw std::runtime_error("DEM unexpected EOF");
        if (txt[p] == 93) { ++p; break; }
        if (txt[p] != 91) throw std::runtime_error("DEM expected [ for mechanism");
        ++p;
        std::string p_str = parse_str_or_num();
        ws();
        if (p >= txt.size() || txt[p] != 44) throw std::runtime_error("DEM expected , after prob");
        ++p;
        ws();
        if (p >= txt.size() || txt[p] != 91) throw std::runtime_error("DEM expected [ for dets");
        ++p;
        std::vector<int> dets;
        while (true) {
            ws();
            if (p >= txt.size()) throw std::runtime_error("DEM EOF in dets");
            if (txt[p] == 93) { ++p; break; }
            char *ep = nullptr;
            long d = std::strtol(txt.c_str() + p, &ep, 10);
            if (ep == txt.c_str() + p || d < 0 || d >= n_det) throw std::runtime_error("DEM bad detector id");
            dets.push_back(static_cast<int>(d));
            p = static_cast<size_t>(ep - txt.c_str());
            ws();
            if (p < txt.size() && txt[p] == 44) ++p;
            else if (p < txt.size() && txt[p] == 93) { ++p; break; }
            else throw std::runtime_error("DEM expected , or ] in dets");
        }
        ws();
        if (p >= txt.size() || txt[p] != 44) throw std::runtime_error("DEM expected , after dets");
        ++p;
        ws();
        std::vector<uint64_t> ow(static_cast<size_t>(now), 0ULL);
        if (p < txt.size() && txt[p] == 91) {
            ++p;
            while (true) {
                ws();
                if (p < txt.size() && txt[p] == 93) { ++p; break; }
                char *ep = nullptr;
                long oi = std::strtol(txt.c_str() + p, &ep, 10);
                if (ep == txt.c_str() + p || oi < 0 || oi >= n_obs) throw std::runtime_error("DEM bad obs id");
                ow[static_cast<size_t>(oi >> 6)] |= (1ULL << (oi & 63));
                p = static_cast<size_t>(ep - txt.c_str());
                ws();
                if (p < txt.size() && txt[p] == 44) ++p;
                else if (p < txt.size() && txt[p] == 93) { ++p; break; }
                else throw std::runtime_error("DEM bad obs list");
            }
        } else {
            // Non-negative arbitrary-size decimal integer mask
            size_t beg = p;
            while (p < txt.size() && std::isdigit(static_cast<unsigned char>(txt[p]))) ++p;
            if (p == beg) throw std::runtime_error("DEM bad obs mask");
            for (size_t i = beg; i < p; ++i) {
                uint64_t carry = static_cast<uint64_t>(txt[i] - 48);
                for (int w = 0; w < now; ++w) {
                    __uint128_t val = static_cast<__uint128_t>(ow[static_cast<size_t>(w)]) * 10u + carry;
                    ow[static_cast<size_t>(w)] = static_cast<uint64_t>(val);
                    carry = static_cast<uint64_t>(val >> 64);
                }
            }
        }
        ws();
        if (p >= txt.size() || txt[p] != 93) throw std::runtime_error("DEM expected ] closing mech");
        ++p;

        int64_t wi = 1;
        if (weights_file.empty()) {
            long double pv = std::strtold(p_str.c_str(), nullptr);
            if (pv <= 0.0L) wi = 1000000000LL;
            else if (pv >= 0.5L) wi = 1;
            else {
                long double wd = std::log((1.0L - pv) / pv);
                long long r = std::llround(wd * static_cast<long double>(scale));
                wi = std::max<int64_t>(1, static_cast<int64_t>(r));
            }
        }
        ad.w_int.push_back(wi);
        for (int d : dets) ad.v_checks.push_back(d);
        ad.v_ptr.push_back(ad.v_checks.size());
        for (int w = 0; w < now; ++w) ad.obs_words.push_back(ow[static_cast<size_t>(w)]);
        ++n_v;
        ws();
        if (p < txt.size() && txt[p] == 44) ++p;
        else if (p < txt.size() && txt[p] == 93) { ++p; break; }
        else throw std::runtime_error("DEM expected , or ] after mech");
    }
    ad.n_v = n_v;

    if (!weights_file.empty()) {
        std::ifstream wf(weights_file);
        if (!wf) throw std::runtime_error("Cannot open --weights-file: " + weights_file);
        ad.w_int.clear();
        int64_t wv = 0;
        while (wf >> wv) ad.w_int.push_back(wv);
        if (static_cast<int>(ad.w_int.size()) != ad.n_v) {
            throw std::runtime_error("weights-file length mismatch vs DEM mechanisms");
        }
    }
    ad.validate_weights_or_throw();
    return ad;
}

static int run_eval_model(const std::string &model_path, const std::string &vec_path) {
    auto mset = bootloops_proofreader::load_int_tree_json_file(model_path);
    std::ifstream vf(vec_path);
    if (!vf) throw std::runtime_error("Cannot open --vectors: " + vec_path);
    std::ostringstream oss;
    oss << vf.rdbuf();
    std::string txt = oss.str();
    bootloops_proofreader::detail_json::Cursor cur{txt, 0};

    int checked = 0;
    int mismatches = 0;
    cur.expect(123);
    if (!cur.consume(125)) {
        while (true) {
            std::string k = cur.parse_str();
            cur.expect(58);
            if (k == "vectors") {
                cur.expect(91);
                if (!cur.consume(93)) {
                    while (true) {
                        cur.expect(123);
                        bootloops_proofreader::ShotFeatures sf;
                        std::vector<std::pair<std::string, int64_t>> exp_preds;
                        if (!cur.consume(125)) {
                            while (true) {
                                std::string vk = cur.parse_str();
                                cur.expect(58);
                                if (vk == "features") {
                                    cur.expect(91);
                                    int fi = 0;
                                    if (!cur.consume(93)) {
                                        while (true) {
                                            int64_t val = cur.parse_i64();
                                            if (fi < bootloops_proofreader::kNumShotFeatures) sf.f[fi] = val;
                                            ++fi;
                                            if (!cur.consume(44)) { cur.expect(93); break; }
                                        }
                                    }
                                } else if (vk == "expected") {
                                    cur.expect(123);
                                    if (!cur.consume(125)) {
                                        while (true) {
                                            std::string mn = cur.parse_str();
                                            cur.expect(58);
                                            int64_t mv = cur.parse_i64();
                                            exp_preds.push_back({mn, mv});
                                            if (!cur.consume(44)) { cur.expect(125); break; }
                                        }
                                    }
                                } else {
                                    cur.skip_val();
                                }
                                if (!cur.consume(44)) { cur.expect(125); break; }
                            }
                        }
                        for (const auto &ep : exp_preds) {
                            const auto *om = mset.find(ep.first);
                            if (!om) throw std::runtime_error("Model missing: " + ep.first);
                            int64_t got = bootloops_proofreader::eval_int_tree_ensemble(om->view(), sf);
                            ++checked;
                            if (got != ep.second) {
                                ++mismatches;
                                std::cerr << "MISMATCH model=" << ep.first << " got=" << got << " expected=" << ep.second << "\n";
                            }
                        }
                        if (!cur.consume(44)) { cur.expect(93); break; }
                    }
                }
            } else {
                cur.skip_val();
            }
            if (!cur.consume(44)) { cur.expect(125); break; }
        }
    }
    std::cout << "{\"checked\":" << checked << ",\"mismatches\":" << mismatches << ",\"manifest_sha256\":\"" << mset.manifest_sha256 << "\"}\n";
    return mismatches == 0 ? 0 : 1;
}

} // namespace

int main(int argc, char **argv) {
    try {
        std::string dem_path, shots_path, cand_path, trig_path, weights_file;
        std::string model_path, vec_path;
        int64_t scale = 1000000LL;
        int64_t min_margin = 0;
        bool no_arbiter = false;
        bool base_valid_default = true;

        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&](const std::string &f) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing arg for " + f);
                return argv[++i];
            };
            if (a == "--dem") dem_path = need(a);
            else if (a == "--shots") shots_path = need(a);
            else if (a == "--candidates") cand_path = need(a);
            else if (a == "--triggers") trig_path = need(a);
            else if (a == "--weights-file") weights_file = need(a);
            else if (a == "--scale") scale = std::stoll(need(a));
            else if (a == "--margin") min_margin = std::stoll(need(a));
            else if (a == "--no-arbiter") no_arbiter = true;
            else if (a == "--eval-model") model_path = need(a);
            else if (a == "--vectors") vec_path = need(a);
            else throw std::runtime_error("Unknown arg: " + a);
        }

        if (!model_path.empty()) {
            if (vec_path.empty()) throw std::runtime_error("--eval-model requires --vectors");
            return run_eval_model(model_path, vec_path);
        }
        if (dem_path.empty() || cand_path.empty()) {
            throw std::runtime_error("Usage: proofreader_cli --dem DEM.json --shots FILE|- --candidates FILE [--triggers FILE] [--weights-file FILE] [--margin N] [--no-arbiter]");
        }

        auto ad = load_sparse_v1_dem(dem_path, scale, weights_file);
        bootloops_proofreader::ExactArbiter arb(ad);

        std::ifstream sf_in;
        std::istream *shots_is = &std::cin;
        if (!shots_path.empty() && shots_path != "-") {
            sf_in.open(shots_path);
            if (!sf_in) throw std::runtime_error("Cannot open --shots: " + shots_path);
            shots_is = &sf_in;
        }
        std::ifstream cf_in(cand_path);
        if (!cf_in) throw std::runtime_error("Cannot open --candidates: " + cand_path);
        std::ifstream tf_in;
        if (!trig_path.empty()) {
            tf_in.open(trig_path);
            if (!tf_in) throw std::runtime_error("Cannot open --triggers: " + trig_path);
        }

        std::string sline, cline, tline;
        while (std::getline(*shots_is, sline)) {
            sline = trim(sline);
            if (sline.empty()) continue;
            if (!std::getline(cf_in, cline)) throw std::runtime_error("Candidate file ended early");
            int trig_flag = 1;
            if (tf_in.is_open()) {
                if (!std::getline(tf_in, tline)) throw std::runtime_error("Triggers file ended early");
                trig_flag = std::atoi(trim(tline).c_str()) != 0 ? 1 : 0;
            }
            auto dets = parse_syndrome_line(sline, ad.n_c);
            std::vector<uint8_t> syn(static_cast<size_t>(ad.n_c), 0);
            for (int d : dets) syn[static_cast<size_t>(d)] ^= 1u;

            // Split semicolon-separated candidates: c0;c1;c2...
            std::vector<std::vector<uint8_t>> cands;
            cline = trim(cline);
            size_t pos = 0;
            while (true) {
                size_t semi = cline.find(59, pos);
                std::string part = (semi == std::string::npos) ? cline.substr(pos) : cline.substr(pos, semi - pos);
                auto idxs = parse_int_list_csv(part);
                for (int v : idxs) {
                    if (v < 0 || v >= ad.n_v) throw std::runtime_error("Candidate mech out of range: " + std::to_string(v));
                }
                cands.push_back(bootloops_proofreader::mod2_dedup_indices(idxs, ad.n_v));
                if (semi == std::string::npos) break;
                pos = semi + 1;
            }
            if (cands.empty()) cands.push_back(std::vector<uint8_t>(static_cast<size_t>(ad.n_v), 0));

            arb.reset(syn, cands[0], base_valid_default);
            int winner = arb.best_valid() ? 0 : -1;
            if (trig_flag) {
                for (size_t k = 1; k < cands.size(); ++k) {
                    if (no_arbiter) {
                        if (!arb.best_valid() && arb.force_accept_if_valid(cands[k])) {
                            winner = static_cast<int>(k);
                            break;
                        }
                    } else if (arb.consider(cands[k], min_margin)) {
                        winner = static_cast<int>(k);
                    }
                }
            }
            std::cout << format_obs_hex(arb.best_obs())
                      << " " << (arb.best_valid() ? 1 : 0)
                      << " " << (arb.best_valid() ? arb.best_cost() : -1)
                      << " " << winner << "\n";
        }
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 2;
    }
}
