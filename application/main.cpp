#include "boltzpgd.hpp"
#include "fileio.hpp"
#include "functions.hpp"
#include "spatiovelmesh.hpp"
#include "quadrature.hpp"
#include "sptangsolver.hpp"
#include "velsolver.hpp"
#include "test.hpp"

int main(int argc, char *argv[])
{
    // load configuration file
    std::cout << "Loading configuration file..." << std::endl;

    test::test_sptangsolver();
    return 0;
}