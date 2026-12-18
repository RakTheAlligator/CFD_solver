#include "app/CompressibleCaseApp.hpp"

int main(const int argc, char **argv)
{
    return cfd::app::compressible_case_main(std::span{argv, static_cast<std::size_t>(argc)},
                                            cfd::app::CompressibleApplication::Common);
}
