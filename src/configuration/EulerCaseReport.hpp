#pragma once

#include "cfd/configuration/EulerCase.hpp"
#include "cfd/mesh/MeshStatistics.hpp"

namespace cfd::configuration
{

enum class ParameterView : std::uint8_t
{
    All,
    Active,
    Modified
};

struct PreparedMeshReport
{
    Index nodes{}, cells{}, faces{};
    MeshStatistics statistics;
    std::string identity;
};

void print_euler_parameters(std::ostream &out, std::span<const Parameter> parameters, bool catalogue,
                            ParameterView view = ParameterView::All);
void write_euler_config_json(std::ostream &out, std::span<const Parameter> parameters, std::string_view case_name,
                             const PreparedMeshReport *mesh, bool catalogue = false);
void write_euler_summary(std::ostream &out, const EulerCase &configuration, const PreparedMeshReport *mesh,
                         ParameterView view);
void write_json_string(std::ostream &out, std::string_view value);

} // namespace cfd::configuration
