#include "colata/AsciiGrid.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

namespace colata{
    namespace{
        [[noreturn]] void fail(const std::filesystem::path& file, const std::string& why){
            throw std::runtime_error(file.string() + ": " + why);
        }

        // Gli stessi caratteri di std::isspace nel locale C, senza la chiamata di funzione per ogni byte.
        constexpr bool isSpace(char ch){ return ch == ' ' || (ch >= '\t' && ch <= '\r'); }

        struct Tokens{
            std::string_view text;
            size_t pos = 0;

            std::string_view next() {
                while (pos < text.size() && isSpace(text[pos])) ++pos;
                const std::size_t start = pos;
                while (pos < text.size() && !isSpace(text[pos])) ++pos;
                return text.substr(start, pos - start);
            }

            std::string_view peek() {
                const std::size_t saved = pos;
                const std::string_view t = next();
                pos = saved;
                return t;
            }
        };

        std::string lower(std::string_view s){
            std::string out(s);
            std::ranges::transform(out, out.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            return out;
        }

        template <class T>
        T parseNumber(const std::filesystem::path& file, std::string_view token, const char* what){
            T value{};
            const auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), value);
            if(ec == std::errc::result_out_of_range) fail(file, std::string(what) + ": numero fuori intervallo '" + std::string(token) + "'");
            if(ec != std::errc{} || end != token.data() + token.size()) fail(file, std::string(what) + ": numero non valido '" + std::string(token) + "'");
            // from_chars accetta "nan" e "inf": con un NaN nessun confronto col nodata funziona più.
            if constexpr(std::is_floating_point_v<T>)
                if(!std::isfinite(value)) fail(file, std::string(what) + ": valore non finito '" + std::string(token) + "'");
            return value;
        }
    }

    AsciiGrid readAsciiGrid(const std::filesystem::path& file){
        std::ifstream in(file, std::ios::binary);
        if(!in) fail(file, "Impossibile aprire il file");
        std::string text(std::filesystem::file_size(file), '\0');
        in.read(text.data(), static_cast<std::streamsize>(text.size()));
        if(static_cast<std::size_t>(in.gcount()) != text.size()) fail(file, "errore di lettura");
        Tokens tok{text};

        AsciiGrid g;
        bool seen[5] = {};
        const std::string_view names[5] = {"ncols", "nrows", "xllcorner", "yllcorner", "cellsize"};

        while(true){
            const std::string_view t = tok.peek();
            if(t.empty() || !std::isalpha(static_cast<unsigned char>(t[0]))) break;
            tok.next();

            const std::string key = lower(t);
            const std::string_view value = tok.next();
            if(value.empty()) fail(file, std::string("header: manca il valore di ") + key);

            const auto known = std::ranges::find(names, key);
            if(known != std::end(names) ? seen[known - names] : g.hasNoData && key == "nodata_value")
                fail(file, "header: chiave ripetuta '" + std::string(t) + "'");

            if(key == "ncols") g.cols = parseNumber<int>(file, value, "ncols"), seen[0] = true;
            else if (key == "nrows") g.rows = parseNumber<int>(file, value, "nrows"), seen[1] = true;
            else if (key == "xllcorner") g.xll = parseNumber<double>(file, value, "xllcorner"), seen[2] = true;
            else if (key == "yllcorner") g.yll = parseNumber<double>(file, value, "yllcorner"), seen[3] = true;
            else if (key == "cellsize") g.cellSize = parseNumber<double>(file, value, "cellsize"), seen[4] = true;
            else if (key == "nodata_value") g.nodata = parseNumber<double>(file, value, "NODATA_value"), g.hasNoData = true;
            else fail(file, "header: chiave non supportata '" + std::string(t) + "'");
        }

        for(int k = 0; k < 5; ++k) if(!seen[k]) fail(file, "header incompleto, manca: " + std::string(names[k]));

        if(g.rows <= 0 || g.cols <= 0 || !(g.cellSize > 0)) fail(file, "header: nrows, ncols e cellsize devono essere > 0");

        const size_t count = static_cast<size_t>(g.rows) * static_cast<size_t>(g.cols);
        // Ogni valore occupa almeno 2 byte (cifra e separatore): un header falso non deve far allocare memoria a caso.
        if(count > (text.size() - tok.pos + 1) / 2)
            fail(file, "valori mancanti: il file è troppo corto per " + std::to_string(count) + " valori");
        g.values.resize(count);

        for (std::size_t k = 0; k < count; ++k) {
            const std::string_view t = tok.next();
            if (t.empty()) fail(file, "valori mancanti: letti " + std::to_string(k) + " su " + std::to_string(count));
            g.values[k] = parseNumber<Real>(file, t, "valore");
        }

        if (!tok.next().empty()) fail(file, "valori in più dopo i " + std::to_string(count) + " attesi");
        return g;
    }

    void writeAsciiGrid(const std::filesystem::path& file, const AsciiGrid& g) {
        if (g.values.size() != static_cast<std::size_t>(g.rows) * static_cast<std::size_t>(g.cols))
            throw std::invalid_argument(file.string() + ": values non ha rows · cols elementi");

        std::ofstream out(file, std::ios::binary);
        if (!out) fail(file, "impossibile scrivere il file");

        std::string text;  // una riga alla volta: scrivere valore per valore sullo stream costa di più
        auto put = [&](auto value) {
            char buf[64];
            const auto [end, ec] = std::to_chars(buf, buf + sizeof buf, value);  // forma più corta, si rilegge uguale
            text.append(buf, end);
        };

        text = "ncols " + std::to_string(g.cols) + "\nnrows " + std::to_string(g.rows) + "\nxllcorner ";
        put(g.xll);
        text += "\nyllcorner ";
        put(g.yll);
        text += "\ncellsize ";
        put(g.cellSize);
        text += "\nNODATA_value ";
        put(g.nodata);
        text += '\n';

        for (int r = 0; r < g.rows; ++r) {
            for (int c = 0; c < g.cols; ++c) {
                if (c) text += ' ';
                put(g.values[static_cast<std::size_t>(r) * g.cols + c]);
            }
            text += '\n';
            out.write(text.data(), static_cast<std::streamsize>(text.size()));
            text.clear();
        }
        out.close();  // svuota il buffer: un disco pieno si vede solo qui
        if (!out) fail(file, "errore di scrittura");
    }

    bool sameGeometry(const AsciiGrid& a, const AsciiGrid& b) {
        return a.rows == b.rows && a.cols == b.cols && a.xll == b.xll && a.yll == b.yll && a.cellSize == b.cellSize;
    }
}
