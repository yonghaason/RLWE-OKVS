#include "UnitTests.h"
#include "OKVS_tests.h"
#include "OPRF_tests.h"
#include "PSO_tests.h"
#include "GMW_tests.h"
#include "SEQ_tests.h"
#include "SSPMT_tests.h"
#include "Dense_tests.h"
#include "Noise_tests.h"
#ifdef RLWE_CRT32
#include "CRT_tests.h"
#endif /* RLWE_CRT32 */
#include "PS_tests.h"

#include <functional>

namespace rlweOkvsTests {
    oc::TestCollection Tests([](oc::TestCollection& t) {

    t.add("OKVS_width_test                  ", width_test);
    t.add("SSPMT_net_test                   ", sspmt_net_test);
    t.add("PSU_net_test                     ", psu_net_test);
    t.add("PSI_card_net_test                ", psi_card_net_test);
    t.add("PSI_sum_net_test                 ", psi_sum_net_test);
    t.add("PSI_threshold_net_test           ", psi_threshold_net_test);

    t.add("Dense_sequencing_test            ", dense_sequencing_test);
    t.add("Dense_HE_decode_test             ", dense_he_decode_test);

    t.add("Sequencing_test                  ", opti_sequencing_test);
    t.add("SSPMT_test                       ", sspmt_test);
    t.add("PSI_card_test                    ", psi_card_test);
    t.add("PSI_sum_test                     ", psi_sum_test);
    t.add("PSI_threshold_test               ", psi_threshold_test);
    t.add("PSU_test                         ", psu_test);
    t.add("Noise_profile_test               ", noise_profile_test);
#ifdef RLWE_CRT32

    t.add("CRT_unit_test                    ", crt_unit_test);
#endif /* RLWE_CRT32 */

    });
}
