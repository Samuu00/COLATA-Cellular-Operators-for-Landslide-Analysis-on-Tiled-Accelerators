#include "colata/Config.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace colata{
    namespace{
        std::string_view trim(std::string_view s){
            const auto first = s.find_first_not_of(" \t\r");
            if (first == std::string_view::npos) return {};
            return s.substr(first, s.find_last_not_of(" \t\r") - first + 1);
        }

        template <class T>
        T number(const KeyValues& kv, const std::string& key){
            const std::string& s = kv.at(key);
            T value{};
            const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), value);
            if(ec == std::errc::result_out_of_range) throw std::runtime_error("config: " + key + " = '" + s + "' è fuori intervallo");
            if(ec != std::errc{} || end != s.data() + s.size()) throw std::runtime_error("config: " + key + " = '" + s + "' non è un numero valido");
            if constexpr(std::is_floating_point_v<T>)
                if(!std::isfinite(value)) throw std::runtime_error("config: " + key + " = '" + s + "' non è un numero finito");
            return value;
        }

        const std::set<std::string> kPathKeys = {"dem", "trails", "output_dir", "source", "scenarios"};
        const std::set<std::string> kKnownKeys = {"dem",         "trails",       "output_dir",
                                                  "source",      "scenarios",    "mode",
                                                  "steps",       "snapshot_every", "stop_outflow_epsilon",
                                                  "reduce_every", "reach_threshold", "p_r",
                                                  "p_epsilon", "threads", "backend"};
    }

    KeyValues readKeyValues(std::istream& in) {
        KeyValues kv;
        std::string line;
        int lineNo = 0;
        while (std::getline(in, line)) {
            ++lineNo;
            std::string_view s = line;
            if (const auto hash = s.find('#'); hash != std::string_view::npos) s = s.substr(0, hash);

            s = trim(s);
            if (s.empty()) continue;

            const auto eq = s.find('=');
            if (eq == std::string_view::npos)
                throw std::runtime_error("config, riga " + std::to_string(lineNo) + ": manca '='");

            const std::string key(trim(s.substr(0, eq)));
            if (key.empty()) throw std::runtime_error("config, riga " + std::to_string(lineNo) + ": chiave vuota");
            if (!kv.emplace(key, trim(s.substr(eq + 1))).second)
                throw std::runtime_error("config, riga " + std::to_string(lineNo) + ": chiave ripetuta '" + key + "'");
        }
        return kv;
    }

    KeyValues parseArgs(int argc, const char* const* argv) {
        KeyValues kv;
        auto add = [&](std::string_view key, std::string_view value) {
            if (!kv.emplace(key, value).second) throw std::runtime_error("argomento ripetuto: --" + std::string(key));
        };
        for (int i = 0; i < argc; ++i) {
            std::string_view a = argv[i];
            if (!a.starts_with("--") || a.size() == 2) throw std::runtime_error("argomento non valido: " + std::string(a));
            a.remove_prefix(2);

            if (const auto eq = a.find('='); eq != std::string_view::npos) {
                add(a.substr(0, eq), a.substr(eq + 1));
            } else {
                if (i + 1 >= argc || std::string_view(argv[i + 1]).starts_with("--"))
                    throw std::runtime_error("manca il valore di --" + std::string(a));
                add(a, argv[++i]);
            }
        }
        return kv;
    }

    RunConfig makeConfig(const KeyValues& kv) {
        for (const auto& [key, value] : kv)
            if (!kKnownKeys.contains(key)) throw std::runtime_error("config: chiave sconosciuta '" + key + "'");
        for (const char* key : {"dem", "output_dir", "steps", "p_r", "p_epsilon"})
            if (!kv.contains(key) || kv.at(key).empty()) throw std::runtime_error(std::string("config: manca la chiave obbligatoria '") + key + "'");

        RunConfig cfg;
        cfg.dem = kv.at("dem");
        cfg.outputDir = kv.at("output_dir");
        if (kv.contains("trails")) cfg.trails = kv.at("trails");
        if (kv.contains("source")) cfg.source = kv.at("source");
        if (kv.contains("scenarios")) cfg.scenarios = kv.at("scenarios");

        cfg.steps = number<int>(kv, "steps");
        if (kv.contains("snapshot_every")) cfg.snapshotEvery = number<int>(kv, "snapshot_every");
        if (kv.contains("reduce_every")) cfg.reduceEvery = number<int>(kv, "reduce_every");
        if (kv.contains("stop_outflow_epsilon")) cfg.stopOutflowEpsilon = number<Real>(kv, "stop_outflow_epsilon");
        if (kv.contains("reach_threshold")) cfg.reachThreshold = number<Real>(kv, "reach_threshold");
        if (kv.contains("threads")) cfg.threads = number<int>(kv, "threads");
        cfg.params.p_r = number<Real>(kv, "p_r");
        cfg.params.p_epsilon = number<Real>(kv, "p_epsilon");

        const std::string mode = kv.contains("mode") ? kv.at("mode") : "domain";
        if (mode == "domain") cfg.mode = RunConfig::Mode::Domain;
        else if (mode == "scenarios") cfg.mode = RunConfig::Mode::Scenarios;
        else throw std::runtime_error("config: mode deve essere domain o scenarios, non '" + mode + "'");

        const std::string backend = kv.contains("backend") ? kv.at("backend") : "cpu";
        if (backend == "cpu") cfg.backend = RunConfig::Backend::Cpu;
        else if (backend == "cuda") cfg.backend = RunConfig::Backend::Cuda;
        else throw std::runtime_error("config: backend deve essere cpu o cuda, non '" + backend + "'");

        if (cfg.steps <= 0) throw std::runtime_error("config: steps deve essere > 0");
        if (cfg.reduceEvery <= 0) throw std::runtime_error("config: reduce_every deve essere > 0");
        if (cfg.snapshotEvery < 0) throw std::runtime_error("config: snapshot_every deve essere >= 0");
        if (!(cfg.params.p_r > 0 && cfg.params.p_r <= 1)) throw std::runtime_error("config: p_r deve stare in ]0, 1]");
        if (!(cfg.params.p_epsilon >= 0)) throw std::runtime_error("config: p_epsilon deve essere >= 0");
        if (cfg.stopOutflowEpsilon < 0) throw std::runtime_error("config: stop_outflow_epsilon deve essere >= 0");
        if (cfg.reachThreshold < 0) throw std::runtime_error("config: reach_threshold deve essere >= 0");
        // Un valore enorme farebbe creare al runtime OpenMP migliaia di thread: si rifiuta prima.
        if (cfg.threads < 0 || cfg.threads > 1024) throw std::runtime_error("config: threads deve stare in [0, 1024]");
        if (cfg.mode == RunConfig::Mode::Domain && cfg.source.empty()) throw std::runtime_error("config: il modo domain richiede 'source'");
        if (cfg.mode == RunConfig::Mode::Scenarios && cfg.scenarios.empty()) throw std::runtime_error("config: il modo scenarios richiede 'scenarios'");
        return cfg;
    }

    RunConfig loadConfig(const std::filesystem::path& file, const KeyValues& overrides) {
        std::ifstream in(file);
        if (!in) throw std::runtime_error("impossibile aprire il config " + file.string());
        KeyValues kv = readKeyValues(in);
        const std::filesystem::path base = file.parent_path();
        for (auto& [key, value] : kv)
            if (kPathKeys.contains(key) && !value.empty() && std::filesystem::path(value).is_relative()) value = (base / value).string();
        for (const auto& [key, value] : overrides) kv[key] = value;
        return makeConfig(kv);
    }
}
