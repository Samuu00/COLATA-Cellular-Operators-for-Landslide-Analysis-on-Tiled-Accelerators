#pragma once

#include <mpi.h>

#include "Grid.hpp"
#include "Real.hpp"

namespace colata{
    // Cosa si scambia con i vicini sopra e sotto:
    //   Elevation: z, una volta all'inizio
    //   Thickness: h, prima di σ1
    //   OutflowsSouthNorth: i deflussi di bordo, prima di σ2
    enum class HaloField{ Elevation, Thickness, OutflowsSouthNorth };

    // Quattro righe (cols elementi ciascuna) nella memoria del backend. Per OutflowsSouthNorth non stanno nello
    // stesso array: al rank sopra serve o[nord] della mia prima riga, al rank sotto o[sud] della mia ultima.
    struct HaloRows{
        Real* sendUp;     // prima riga locale     → rank sopra
        Real* sendDown;   // ultima riga locale    → rank sotto
        Real* recvAbove;  // halo sopra  ← ultima riga del rank sopra
        Real* recvBelow;  // halo sotto  ← prima riga del rank sotto
    };

    // MPI_Sendrecv con il rank sopra e sotto; MPI_PROC_NULL ai bordi del dominio (l'halo lì resta com'è).
    // Con un rank solo non fa niente. I puntatori sono sull'host: CudaBackend passa da un buffer pinned e copia con commitHalo.
    void exchangeHalo(const Grid& g, const HaloRows& rows, MPI_Comm comm);
}
