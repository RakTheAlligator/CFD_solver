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

struct NavierStokesPreparationReport
{
    double time{}, minimum_density{}, minimum_pressure{};
    Index accepted{}, rejected{};
    double combined_step{}, convective_step{};
    std::optional<double> diffusive_step;
};

struct PreparedMeshReport
{
    Index nodes{}, cells{}, faces{};
    MeshStatistics statistics;
    std::string identity;
    std::optional<NavierStokesPreparationReport> navier_stokes{};
};

void print_euler_parameters(std::ostream &out, std::span<const Parameter> parameters, bool catalogue,
                            ParameterView view = ParameterView::All);
void write_euler_config_json(std::ostream &out, std::span<const Parameter> parameters, std::string_view case_name,
                             const PreparedMeshReport *mesh, bool catalogue = false);
void write_case_summary(std::ostream &out, std::span<const Parameter> parameters, std::string_view case_name,
                        bool laminar, const PreparedMeshReport *mesh, ParameterView view);
void write_json_string(std::ostream &out, std::string_view value);

} // namespace cfd::configuration
