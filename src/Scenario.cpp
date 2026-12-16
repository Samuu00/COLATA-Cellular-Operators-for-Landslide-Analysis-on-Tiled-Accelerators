#include "colata/Scenario.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

namespace colata{
    namespace{
        std::string_view trim(std::string_view s){
            const auto first = s.find_first_not_of(" \t\r");
            if(first == std::string_view::npos) return {};
            return s.substr(first, s.find_last_not_of(" \t\r") - first + 1);
        }

        std::vector<std::string_view> split(std::string_view line){
            std::vector<std::string_view> fields;
            std::size_t start = 0;
            while(true){
                const auto comma = line.find(',', start);
                fields.push_back(trim(line.substr(start, comma == std::string_view::npos ? comma : comma - start)));
                if(comma == std::string_view::npos) return fields;
                start = comma + 1;
            }
        }

        template <class T>
        T number(std::string_view s, int lineNo, const char* what){
            T value{};
            const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), value);
            if(ec != std::errc{} || end != s.data() + s.size())
                throw std::runtime_error("scenari, riga " + std::to_string(lineNo) + ": " + what + " = '" + std::string(s) + "' non è un numero valido");
            if constexpr(std::is_floating_point_v<T>)
                if(!std::isfinite(value))
                    throw std::runtime_error("scenari, riga " + std::to_string(lineNo) + ": " + what + " non è finito");
            return value;
        }

        [[noreturn]] void bad(int lineNo, const std::string& why){
            throw std::runtime_error("scenari, riga " + std::to_string(lineNo) + ": " + why);
        }
    }

    std::vector<Scenario> readScenarios(const std::filesystem::path& file, const ModelParams& defaults){
        std::ifstream in(file);
        if(!in) throw std::runtime_error("impossibile aprire il file degli scenari " + file.string());

        constexpr std::string_view kHeader = "id,x,y,radius,thickness,p_r,p_epsilon";
        std::vector<Scenario> scenarios;
        std::set<int> ids;
        std::string line;
        int lineNo = 0;
        bool headerSeen = false;

        while(std::getline(in, line)){
            ++lineNo;
            std::string_view s = line;
            if(const auto hash = s.find("#"); hash != std::string_view::npos) s = s.substr(0, hash);
            s = trim(s);
            if(s.empty()) continue;

            if(!headerSeen){
                std::string normalized;
                for(const auto f : split(s)) normalized += (normalized.empty() ? "" : ",") + std::string(f);
                if(normalized != kHeader) bad(lineNo, "l'intestazione deve essere " + std::string(kHeader));
                headerSeen = true;
                continue;
            }

            const auto f = split(s);
            if(f.size() != 7) bad(lineNo, "attesi 7 campi, trovati " + std::to_string(f.size()));

            Scenario sc;
            sc.id = number<int>(f[0], lineNo, "id");
            sc.x = number<double>(f[1], lineNo, "x");
            sc.y = number<double>(f[2], lineNo, "y");
            sc.radius = number<Real>(f[3], lineNo, "radius");
            sc.thickness = number<Real>(f[4], lineNo, "thickness");

            sc.params.p_r = f[5].empty() ? defaults.p_r : number<Real>(f[5], lineNo, "p_r");
            sc.params.p_epsilon = f[6].empty() ? defaults.p_epsilon : number<Real>(f[6], lineNo, "p_epsilon");

            if(sc.id < 0) bad(lineNo, "id negativo");
            if(!ids.insert(sc.id).second) bad(lineNo, "id ripetuto " + std::to_string(sc.id));
            if(!(sc.radius > 0)) bad(lineNo, "radius deve essere > 0");
            if(!(sc.thickness > 0)) bad(lineNo, "thickness deve essere > 0");
            if(!(sc.params.p_r > 0 && sc.params.p_r <= 1)) bad(lineNo, "p_r deve stare in ]0, 1]");
            if(!(sc.params.p_epsilon >= 0)) bad(lineNo, "p_epsilon deve essere >= 0");
            scenarios.push_back(sc);
        }
        
        if(!headerSeen) throw std::runtime_error(file.string() + ": file vuoto");
        if(scenarios.empty()) throw std::runtime_error(file.string() + ": nessuno scenario");
        return scenarios;      
    }

    std::vector<std::size_t> sourceCells(const Scenario& s, const Georef& geo, std::span<const Real> z, Real nodata){
        if(z.size() != static_cast<std::size_t>(geo.rows) * static_cast<std::size_t>(geo.cols))
            throw std::invalid_argument("sourceCells: z non ha rows · cols valori");
        const double radius = static_cast<double>(s.radius), cs = geo.cellSize;

        // Centro della cella (r, c): x = xll + (c + 0.5)·cs, y = yll + (rows - r - 0.5)·cs. Il rettangolo è
        // allargato di una cella: un centro sul cerchio non si perde per arrotondamento, decide il test della distanza.
        const double cMin = std::ceil((s.x - radius - geo.xll) / cs - 0.5) - 1, cMax = std::floor((s.x + radius - geo.xll) / cs - 0.5) + 1;
        const double rMin = std::ceil(geo.rows - 0.5 - (s.y + radius - geo.yll) / cs) - 1, rMax = std::floor(geo.rows - 0.5 - (s.y - radius - geo.yll) / cs) + 1;

        std::vector<std::size_t> cells;
        if(cMax < 0 || rMax < 0 || cMin > geo.cols - 1 || rMin > geo.rows - 1) return cells;
        const int c0 = static_cast<int>(std::max(cMin, 0.0)), c1 = static_cast<int>(std::min(cMax, geo.cols - 1.0));
        const int r0 = static_cast<int>(std::max(rMin, 0.0)), r1 = static_cast<int>(std::min(rMax, geo.rows - 1.0));

        for(int r = r0; r <= r1; ++r){
            const double dy = geo.yll + (geo.rows - r - 0.5) * cs - s.y;

            for(int c = c0; c <= c1; ++c){
                const double dx = geo.xll + (c + 0.5) * cs - s.x;
                const std::size_t i = static_cast<std::size_t>(r) * geo.cols + c;

                if(dx * dx + dy * dy <= radius * radius && z[i] != nodata) cells.push_back(i);
            }
        }

        return cells;
    }
}
