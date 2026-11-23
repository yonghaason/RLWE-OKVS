#include "cryptoTools/Common/CLP.h"
#include "tests/UnitTests.h"

int main(int argc, char** argv)
{
    oc::CLP clp(argc, argv);

    oc::TestCollection tests;
    tests += rlweOkvsTests::Tests;
    return tests.runIf(clp) == oc::TestCollection::Result::failed ? 1 : 0;
}
