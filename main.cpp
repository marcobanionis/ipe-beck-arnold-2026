#include <iostream>
#include <vector>
#include "IPE.h"
#include "ReportGenerator.h"

int main() {
    try {
        // Capitulo 1: Listas de Exercicios (Beck 1977)
        IPE::DadosXY ex5_9 = IPE::loadXY("dados/ex_5.9.csv");
        IPE::Results res = IPE::calculate(ex5_9.X, ex5_9.Y);
        IPE::DadosXY ex5_27 = IPE::loadXY("dados/ex_5.27.csv");
        IPE::DadosXY ex5_29 = IPE::loadXY("dados/ex_5.29.csv");

        // Capitulo 2: Relatorios Experimentais

        // Capitulo 2: Experimento 1 (Transferencia de Calor Transiente)
        IPE::SerieExp1 exp1_aq   = IPE::loadSerieExp1("dados/experimento_1_aquecimento_tratado.csv");
        IPE::SerieExp1 exp1_resf = IPE::loadSerieExp1("dados/experimento_1_resfriamento_tratado.csv");

        // Estima parametros via Gauss-Newton isolando resfriamento a partir de t = 31.5s
        IPE::GaussNewtonExp1Result gnAl = IPE::ajustarExponencialExp1("Aluminio", exp1_resf.tempo, exp1_resf.aluminio, exp1_resf.controle, 31.5);
        IPE::GaussNewtonExp1Result gnCu = IPE::ajustarExponencialExp1("Cobre",    exp1_resf.tempo, exp1_resf.cobre,    exp1_resf.controle, 31.5);

        // Propriedades fisicas e geometricas (Aluminio: k=237, rho=2700, cp=900 | Cobre: k=401, rho=8960, cp=385)
        IPE::MaterialProps propAl = IPE::calcularPropriedadesMaterial("Aluminio", 10.3, 15.0, 237.0, 2700.0, 900.0, gnAl.beta_ols[2]);
        IPE::MaterialProps propCu = IPE::calcularPropriedadesMaterial("Cobre",    15.2, 15.7, 401.0, 8960.0, 385.0, gnCu.beta_ols[2]);

        // Capitulo 2: Experimento 2
        IPE::DadosExperimento2 exp2 = IPE::loadExperimento2("dados/experimento_2.csv");

        std::vector<IPE::EnsaioExp2> dadosExp2;
        for (size_t i = 0; i < exp2.delta_p.size(); ++i) {
            IPE::EnsaioExp2 e{};
            e.id      = static_cast<int>(i + 1);
            e.dP_mBar = exp2.delta_p[i];
            e.T_amb   = exp2.t_ambiente[i];
            e.T_e     = exp2.t_entrada[i];
            e.T_sup   = exp2.t_superficie[i];
            e.T_s     = exp2.t_saida[i];
            dadosExp2.push_back(e);
        }
        IPE::ResultadoExp2 resExp2 = IPE::resolverExperimento2(dadosExp2);


        // Capitulo 3: Trabalho Final (Analise Pura do Ruido PIV)
        IPE::SeriePIV piv = IPE::loadSeriePIV("dados/serie_V_L0_C0.csv");
        IPE::RuidoPIVResults ruidoPIV = IPE::analisarRuidoPIV(piv.V, 30, 25);

        std::cout << "=== Resumo Trabalho Final (Ruido PIV) ===\n"
                  << "N amostras: " << ruidoPIV.N << "\n"
                  << "Beta1 OLS : " << ruidoPIV.beta1_ols << " px/frame\n"
                  << "Beta1 WLS : " << ruidoPIV.beta1_wls << " px/frame\n"
                  << "Sigma ruído: " << ruidoPIV.sigma_ruido << " px/frame\n";

        // Gera o relatorio completo IPE.pdf com os 3 capitulos
          ReportGenerator::generatePDF(
            "IPE", ex5_9.X, ex5_9.Y, res, exp2, ex5_27, ex5_29, exp1_aq, exp1_resf, propAl, propCu, gnAl, gnCu, piv, ruidoPIV, resExp2, false
        );

        std::cout << "PDF gerado com sucesso: IPE.pdf" << std::endl;
    }
    catch (const std::exception& e) {
        std::cerr << "Erro: " << e.what() << std::endl;
    }

    return 0;
}