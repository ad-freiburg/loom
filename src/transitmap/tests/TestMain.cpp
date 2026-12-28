// Copyright 2016
// Author: Patrick Brosi

#include <sstream>

#include "shared/rendergraph/RenderGraph.h"
#include "util/Misc.h"
#include "util/Test.h"

#define private public
#include "transitmap/output/SvgRenderer.h"
#undef private

using transitmapper::label::Labeller;
using transitmapper::output::RenderParams;
using transitmapper::output::SvgRenderer;
using util::geo::PolyLine;

// _____________________________________________________________________________
int main(int argc, char** argv) {
  UNUSED(argc);
  UNUSED(argv);

  transitmapper::config::Config cfg;
  cfg.outputResolution = 1;
  RenderParams params{200, 100, 0, 0};

  // ___________________________________________________________________________
  {
    Labeller labels(&cfg);
    labels._stationLabels.push_back(
        {{{60, 60}, {80, 60}}, {}, 10, false, 0, 0, {}, {"a", "East", {}}});
    labels._stationLabels.push_back(
        {{{60, 30}, {40, 30}}, {}, 10, false, 4, 0, {}, {"b", "West", {}}});

    std::ostringstream out;
    SvgRenderer(&out, &cfg).renderStationLabels(labels, params);
    auto svg = out.str();
    TEST(svg.find("M60 40 L60 40 L80 40 L120 40"), !=, std::string::npos);
    TEST(svg.find("startOffset=\"0\" text-anchor=\"start\""), !=,
         std::string::npos);
    TEST(svg.find("M0 70 L0 70 L40 70 L60 70"), !=, std::string::npos);
    TEST(svg.find("startOffset=\"100%\" text-anchor=\"end\""), !=,
         std::string::npos);
  }

  // ___________________________________________________________________________
  {
    Labeller labels(&cfg);
    shared::linegraph::Line line("r", "R1", "ff0000");
    PolyLine<double> path({{40, 60}, {50, 60}, {50, 50}});
    labels._lineLabels.push_back({path, 0, 10, {&line}});

    std::ostringstream out;
    SvgRenderer(&out, &cfg).renderLineLabels(labels, params);
    auto svg = out.str();
    TEST(svg.find("M25 40 L25 40 L40 40 L50 40 L50 50 L50 65"), !=,
         std::string::npos);
    TEST(svg.find("startOffset=\"50%\" text-anchor=\"middle\""), !=,
         std::string::npos);
  }

  return 0;
}
