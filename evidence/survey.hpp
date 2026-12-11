#pragma once
#include "thermal/integrate.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace thermal {
struct SurveyPoint {
    std::string stage;
    std::string probe;
    double observed;
    double tolerance;
};
struct SurveyResult {
    SurveyPoint reference;
    double predicted;
    double difference;
    bool within;
};

std::vector<SurveyPoint> read_survey(const std::filesystem::path& path);
std::vector<SurveyPoint> parse_survey(const std::string& bytes);
std::vector<SurveyResult> compare_survey(const Config& config, const Run& run,
    const std::vector<SurveyPoint>& measurements);
std::string survey_report(const std::vector<SurveyResult>& results);

// Signed-style certificate for an already-confirmed independent fixed-probe
// comparison.  The body binds the scenario and the exact survey bytes and
// embeds the deterministic comparison report.
std::string render_certificate(const Config& config, const Run& run,
    const std::vector<SurveyPoint>& measurements, const std::string& survey_bytes,
    const std::vector<SurveyResult>& results);
void verify_certificate(const std::filesystem::path& certificate_path,
    const Config& config, const std::filesystem::path& survey_path);
}
