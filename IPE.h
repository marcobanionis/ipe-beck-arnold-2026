#ifndef IPE_H
#define IPE_H

#include <vector>
#include <string>

class IPE {
public:
    struct Results {
        double mean_x;
        double mean_y;
        double numerator;
        double denominator;
        double b0;
        double b1;
        double S;       // Soma dos quadrados dos residuos
        double s2;      // Variancia residual (MSE)
        double delta;   // n * sum(Xi - X_barra)^2
        double sum_x2;  // sum(Xi^2)
        double var_b0;  // V(b0)
        double var_b1;  // V(b1)
        std::vector<double> y_hat;     // Valores ajustados
        std::vector<double> residuals; // Residuos e_i = Y_i - Y_hat_i
    };

    struct DadosExperimento2 {
        std::vector<double> delta_p;
        std::vector<double> t_ambiente;
        std::vector<double> t_entrada;
        std::vector<double> t_superficie;
        std::vector<double> t_saida;
    };

    struct DadosXY {
        std::vector<double> X;
        std::vector<double> Y;
    };

    // Estruturas para o Trabalho Final (Caracterizacao Pura do Ruido PIV)
    struct SeriePIV {
        std::vector<int> snapshot;
        std::vector<double> tempo;
        std::vector<double> V;
    };

    struct BinHistograma {
        double centro;
        int contagem;
    };

    struct RuidoPIVResults {
        size_t N;
        double XTX;               // Elemento escalar da matriz X^T * X (= N)
        double beta1_ols;         // Estimativa OLS da media
        double S_ols;             // Soma dos quadrados dos residuos OLS
        double s2_ruido;          // Variancia nao-viesada do ruido: S / (N - 1)
        double sigma_ruido;       // Desvio padrao do ruido: sqrt(s2)
        double var_beta1_ols;     // Variancia do parametro OLS: s2 / N
        double beta1_wls;         // Estimativa WLS (Gauss-Markov por variancia local)
        double var_beta1_wls;     // Variancia do parametro WLS: (X^T W X)^(-1)
        double min_res;
        double max_res;
                // Estratificacao fixa em janelas de 12 quadros (0,10 s)
        size_t tamanho_estrato;
        size_t num_estratos;
        size_t N_estratificado;
        double S_pooled;
        double s2_pooled;
        double sigma_estrato;
        double reducao_variancia_pct;
        double r1_estrato;
        std::vector<double> autocorrelacao_estrato;
        std::vector<double> residuals;       // e_i = V_i - beta1_ols
        std::vector<double> autocorrelacao;  // r_k para lags k = 1..30
        std::vector<BinHistograma> histograma;
    };

    struct SerieExp1 {
        std::vector<double> tempo;
        std::vector<double> controle;
        std::vector<double> cobre;
        std::vector<double> aluminio;
    };

    struct MaterialProps {
        std::string nome;
        double D_mm;
        double H_mm;
        double V_mm3;
        double As_mm2;
        double Lc_mm;
        double k_WmK;     // Condutividade termica
        double rho_kgm3;  // Massa especifica
        double cp_JkgK;   // Calor especifico
        double tau_est;   // Constante de tempo estimada [s]
        double h_conv;    // Coeficiente convectivo estimado [W/(m^2.K)]
        double Bi;        // Numero de Biot = h * Lc / k
    };

    struct GaussNewtonExp1Result {
        std::string material;
        size_t N_recorte;
        double t0_recorte;
        double sigma_controle;    // Desvio padrao do ruido medido no canal Controle
        // OLS
        double beta_ols[3];       // [T_inf, T0 - T_inf, tau]
        double sigma_beta_ols[3]; // Desvio padrao dos parametros OLS (sqrt(diag(P)))
        double S_ols;
        double s2_ols;
        // WLS (Gauss-Markov ponderado pela variancia do canal Controle)
        double beta_wls[3];
        double sigma_beta_wls[3];
        double S_wls;
        // Curvas para graficos
        std::vector<double> t_iso;
        std::vector<double> y_iso;
        std::vector<double> y_hat_ols;
        std::vector<double> y_hat_wls;
        std::vector<double> residuals_ols;
        std::vector<double> sens_tau; // d(eta)/d(tau) ao longo do tempo
    };

// =========================================================================
// ESTRUTURAS E SOLVER DO EXPERIMENTO 2 (CONVECCAO FORCADA INTERNA)
// =========================================================================
struct EnsaioExp2 {
    int id;
    double dP_mBar;
    double T_amb, T_e, T_sup, T_s;
    double T_m;         // Temperatura media de mistura (C)
    double rho;         // Massa especifica do ar (kg/m3)
    double cp;          // Calor especifico (J/kg.K)
    double nu;          // Viscosidade cinematica (m2/s)
    double k;           // Condutividade termica (W/m.K)
    double V_dot_m3h;   // Vazao volumetrica (m3/h)
    double V_vel;       // Velocidade media no tubo (m/s)
    double m_dot;       // Vazao massica (kg/s)
    double Q_dot;       // Taxa de transferencia de calor (W)
    double dT_lm;       // Diferenca de temperatura media logaritmica (C)
    double h_exp;       // Coeficiente convectivo experimental (W/m2.K)
    double Re;          // Numero de Reynolds (-)
    double Nu_exp;      // Numero de Nusselt experimental (-)
    double Nu_est;      // Numero de Nusselt estimado pelo modelo (-)
    double residuo;     // Residuo (Nu_exp - Nu_est)
};

struct ResultadoExp2 {
    std::vector<EnsaioExp2> ensaios;
    double Pr;
    double C_ols, n_ols;        // Estimativa inicial (OLS linearizado)
    double C_gn, n_gn;          // Estimativa nao-linear (Gauss-Newton)
    double sigma_C, sigma_n;    // Desvios-padrao dos parametros (Matriz P)
    double s2;                  // Variancia dos residuos
};

    static ResultadoExp2 resolverExperimento2(const std::vector<EnsaioExp2>& dados_brutos);
    static DadosXY loadXY(const std::string& filepath);
    static DadosExperimento2 loadExperimento2(const std::string& filepath);
    static Results calculate(const std::vector<double>& x, const std::vector<double>& y);
    static SerieExp1 loadSerieExp1(const std::string& filepath);
    static GaussNewtonExp1Result ajustarExponencialExp1(
        const std::string& material,
        const std::vector<double>& tempo,
        const std::vector<double>& temp_amostra,
        const std::vector<double>& temp_controle,
        double t_corte = 31.5
    );
    static MaterialProps calcularPropriedadesMaterial(
        const std::string& nome, double D_mm, double H_mm,
        double k_WmK, double rho_kgm3, double cp_JkgK, double tau_est
    );

    // Novos metodos para o Trabalho Final
    static SeriePIV loadSeriePIV(const std::string& filepath);
    static RuidoPIVResults analisarRuidoPIV(const std::vector<double>& V, size_t max_lag = 30, size_t n_bins = 25);
};

#endif