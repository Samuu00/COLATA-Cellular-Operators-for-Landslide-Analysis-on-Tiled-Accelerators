#include "colata/Simulation.hpp"

#include <limits>
#include <stdexcept>
#include <string>

namespace colata {
    Terrain makeTerrain(const AsciiGrid& dem, const AsciiGrid* trails){
        const std::size_t cells = static_cast<std::size_t>(dem.rows) * static_cast<std::size_t>(dem.cols);
        if ((static_cast<std::size_t>(dem.rows) + 2) * static_cast<std::size_t>(dem.cols) > std::numeric_limits<int>::max())
            throw std::runtime_error("griglia troppo grande: l'indice di cella (int) non basta");
        if (dem.values.size() != cells)
            throw std::runtime_error("il DEM non ha rows · cols valori");

        Terrain t;
        t.grid.globalRows = dem.rows;
        t.grid.cols = dem.cols;
        t.grid.firstRow = 0;
        t.grid.localRows = dem.rows;
        t.grid.cellSize = static_cast<Real>(dem.cellSize);
        // Nodata interno fuori da ogni quota possibile: con quello del DEM (es. 0) una cella valida potrebbe
        // raggiungerlo quando si toglie la sorgente, e sparire con la sua massa.
        t.grid.nodata = std::numeric_limits<Real>::lowest();
        t.geo = {dem.rows, dem.cols, dem.xll, dem.yll, dem.cellSize};

        t.z = dem.values;
        if (dem.hasNoData) {
            const Real demNodata = static_cast<Real>(dem.nodata);
            for (Real& v : t.z)
                if (v == demNodata) v = t.grid.nodata;
        }

        if (trails) {
            if (!sameGeometry(dem, *trails))
                throw std::runtime_error("DEM e sentieri non hanno la stessa geometria (dimensioni, origine, cella)");
            if (trails->values.size() != cells)
                throw std::runtime_error("i sentieri non hanno rows · cols valori");
            t.trails.resize(cells);
            for (std::size_t i = 0; i < cells; ++i)
                // Nodata (anche 255 di un raster a 8 bit) e 0 -> non sentiero.
                t.trails[i] = !(trails->hasNoData && trails->values[i] == static_cast<Real>(trails->nodata)) && trails->values[i] > Real(0.5);
        }
        return t;
    }

    void broadcastTerrain(Terrain& t, MPI_Comm comm){
        const CommInfo ci = commInfo(comm);
        if (ci.size == 1) return;

        // Intestazione: dimensioni, geografia, cella, presenza dei sentieri.
        double head[6] = {double(t.geo.rows), double(t.geo.cols), t.geo.xll, t.geo.yll, t.geo.cellSize, t.trails.empty() ? 0.0 : 1.0};
        MPI_Bcast(head, 6, MPI_DOUBLE, 0, comm);
        if (ci.rank != 0) {
            t.geo = {int(head[0]), int(head[1]), head[2], head[3], head[4]};
            t.grid.globalRows = t.grid.localRows = t.geo.rows;
            t.grid.firstRow = 0;
            t.grid.cols = t.geo.cols;
            t.grid.cellSize = static_cast<Real>(t.geo.cellSize);
            t.grid.nodata = std::numeric_limits<Real>::lowest();
            t.z.resize(static_cast<std::size_t>(t.geo.rows) * t.geo.cols);
            t.trails.resize(head[5] != 0.0 ? t.z.size() : 0);
        }
        MPI_Bcast(t.z.data(), static_cast<int>(t.z.size()), mpiReal(), 0, comm);
        if (head[5] != 0.0) MPI_Bcast(t.trails.data(), static_cast<int>(t.trails.size()), MPI_BYTE, 0, comm);
    }

    InitialState makeInitialState(const AsciiGrid& dem, const AsciiGrid& source) {
        if (!sameGeometry(dem, source))
            throw std::runtime_error("DEM e sorgente non hanno la stessa geometria (dimensioni, origine, cella)");
        const std::size_t cells = static_cast<std::size_t>(dem.rows) * static_cast<std::size_t>(dem.cols);
        if (dem.values.size() != cells || source.values.size() != cells)
            throw std::runtime_error("DEM o sorgente non hanno rows · cols valori");

        Terrain terrain = makeTerrain(dem, nullptr);
        InitialState s;
        s.grid = terrain.grid;
        s.z = std::move(terrain.z);
        s.h.assign(source.values.size(), Real(0));
        const Real srcNodata = static_cast<Real>(source.nodata);
        for (std::size_t i = 0; i < s.z.size(); ++i) {
            const Real thickness = source.values[i];
            const bool hasSource = !(source.hasNoData && thickness == srcNodata);
            if (hasSource && !(thickness >= 0))
                throw std::runtime_error("sorgente: spessore negativo o non valido nella cella " + std::to_string(i));
            if (s.z[i] == s.grid.nodata) {
                if (hasSource) s.droppedThickness += thickness;
                continue;
            }
            if (!hasSource) continue;
            s.h[i] = thickness;
            s.z[i] -= thickness;  // la sorgente si sottrae dalla quota prima del primo passo
        }
        return s;
    }
}
