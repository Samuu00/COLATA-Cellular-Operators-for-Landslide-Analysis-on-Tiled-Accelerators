#include "colata/Simulation.hpp"

#include <limits>
#include <stdexcept>
#include <string>

namespace colata {
    InitialState makeInitialState(const AsciiGrid& dem, const AsciiGrid& source) {
        if (!sameGeometry(dem, source))
            throw std::runtime_error("DEM e sorgente non hanno la stessa geometria (dimensioni, origine, cella)");

        const std::size_t cells = static_cast<std::size_t>(dem.rows) * static_cast<std::size_t>(dem.cols);
        if ((static_cast<std::size_t>(dem.rows) + 2) * static_cast<std::size_t>(dem.cols) > std::numeric_limits<int>::max())
            throw std::runtime_error("griglia troppo grande: l'indice di cella (int) non basta");
        if (dem.values.size() != cells || source.values.size() != cells)
            throw std::runtime_error("DEM o sorgente non hanno rows · cols valori");

        InitialState s;
        s.grid.globalRows = dem.rows;
        s.grid.cols = dem.cols;
        s.grid.firstRow = 0;
        s.grid.localRows = dem.rows;
        s.grid.cellSize = static_cast<Real>(dem.cellSize);
        // Nodata interno fuori da ogni quota possibile: con quello del DEM (es. 0) una cella valida potrebbe
        // raggiungerlo quando si toglie la sorgente, e sparire con la sua massa.
        s.grid.nodata = std::numeric_limits<Real>::lowest();

        s.z = dem.values;
        s.h.assign(source.values.size(), Real(0));
        const Real demNodata = static_cast<Real>(dem.nodata), srcNodata = static_cast<Real>(source.nodata);
        for (std::size_t i = 0; i < s.z.size(); ++i) {
            const Real thickness = source.values[i];
            const bool hasSource = !(source.hasNoData && thickness == srcNodata);
            if (hasSource && !(thickness >= 0))
                throw std::runtime_error("sorgente: spessore negativo o non valido nella cella " + std::to_string(i));
            if (dem.hasNoData && s.z[i] == demNodata) {
                if (hasSource) s.droppedThickness += thickness;
                s.z[i] = s.grid.nodata;
                continue;
            }
            if (!hasSource) continue;
            s.h[i] = thickness;
            s.z[i] -= thickness;  // la sorgente si sottrae dalla quota prima del primo passo
        }
        return s;
    }
}
