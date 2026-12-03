#ifndef REPORT_GENERATOR_H
#define REPORT_GENERATOR_H

#include <string>
#include <vector>
#include "IPE.h"

class ReportGenerator {
public:
    static void generatePDF(
        const std::string& filename,
        const std::vector<double>& x,
        const std::vector<double>& y,
        const IPE::Results& res,
        const IPE::DadosExperimento2& exp2,
        const IPE::DadosXY& ex5_27,
        const IPE::DadosXY& ex5_29,
        const IPE::SerieExp1& exp1_aq,
        const IPE::SerieExp1& exp1_resf,
        const IPE::MaterialProps& propAl,
        const IPE::MaterialProps& propCu,
        const IPE::GaussNewtonExp1Result& gnAl,
        const IPE::GaussNewtonExp1Result& gnCu,
        const IPE::SeriePIV& piv,
        const IPE::RuidoPIVResults& ruidoPIV,
        const IPE::ResultadoExp2& resExp2,
        bool incluirCodigoNoApendice = false
    );
};

#endif