#include "IPE.h"
#include <numeric>
#include <stdexcept>
#include <cmath>
#include <fstream>
#include <sstream>
#include <algorithm>

IPE::Results IPE::calculate(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size() || x.size() <= 2) {
        throw std::invalid_argument("Vetores invalidos ou com pontos insuficientes (n <= 2).");
    }

    size_t n = x.size();
    Results res{};

    res.mean_x = std::accumulate(x.begin(), x.end(), 0.0) / n;
    res.mean_y = std::accumulate(y.begin(), y.end(), 0.0) / n;

    for (size_t i = 0; i < n; ++i) {
        double diff_x = x[i] - res.mean_x;
        res.numerator += diff_x * y[i];
        res.denominator += diff_x * diff_x;
        res.sum_x2 += x[i] * x[i];
    }

    // Item (a)
    res.b1 = res.numerator / res.denominator;
    res.b0 = res.mean_y - (res.b1 * res.mean_x);

    // Item (b) e (c): Valores ajustados, residuos e variancias
    res.y_hat.resize(n);
    res.residuals.resize(n);
    res.S = 0.0;

    for (size_t i = 0; i < n; ++i) {
        res.y_hat[i] = res.b0 + res.b1 * x[i];
        res.residuals[i] = y[i] - res.y_hat[i];
        res.S += res.residuals[i] * res.residuals[i];
    }

    int p = 2; // Dois parametros estimados (b0 e b1)
    res.s2 = res.S / (n - p);
    res.delta = n * res.denominator;
    res.var_b0 = (res.s2 * res.sum_x2) / res.delta;
    res.var_b1 = (n * res.s2) / res.delta;

    return res;
}

IPE::DadosExperimento2 IPE::loadExperimento2(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Erro ao abrir o arquivo: " + filepath);
    }

    DadosExperimento2 dados;
    std::string line;

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');

        std::stringstream ss(line);
        double dp, ta, te, tsup, tsai;
        if (ss >> dp >> ta >> te >> tsup >> tsai) {
            dados.delta_p.push_back(dp);
            dados.t_ambiente.push_back(ta);
            dados.t_entrada.push_back(te);
            dados.t_superficie.push_back(tsup);
            dados.t_saida.push_back(tsai);
        }
    }
    return dados;
}

IPE::DadosXY IPE::loadXY(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Erro ao abrir o arquivo: " + filepath);
    }

    DadosXY dados;
    std::string line;

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');

        std::stringstream ss(line);
        double x_val, y_val;
        if (ss >> x_val >> y_val) {
            dados.X.push_back(x_val);
            dados.Y.push_back(y_val);
        }
    }
    return dados;
}


IPE::SerieExp1 IPE::loadSerieExp1(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Erro ao abrir arquivo Exp 1: " + filepath);
    }
    SerieExp1 dados;
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::stringstream ss(line);
        double t, ctrl, cu, al;
        if (ss >> t >> ctrl >> cu >> al) {
            dados.tempo.push_back(t);
            dados.controle.push_back(ctrl);
            dados.cobre.push_back(cu);
            dados.aluminio.push_back(al);
        }
    }
    return dados;
}

// Helper interno para resolver sistema linear 3x3 (eliminacao de Gauss)
static void resolverSistema3x3(double A[3][3], double b[3], double x[3]) {
    double M[3][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (int i = 0; i < 3; ++i) {
        int pivo = i;
        for (int r = i + 1; r < 3; ++r)
            if (std::abs(M[r][i]) > std::abs(M[pivo][i])) pivo = r;
        std::swap(M[i], M[pivo]);
        for (int r = i + 1; r < 3; ++r) {
            double f = M[r][i] / M[i][i];
            for (int c = i; c < 4; ++c) M[r][c] -= f * M[i][c];
        }
    }
    for (int i = 2; i >= 0; --i) {
        double soma = M[i][3];
        for (int j = i + 1; j < 3; ++j) soma -= M[i][j] * x[j];
        x[i] = soma / M[i][i];
    }
}

// Helper interno para inverter matriz 3x3 (Matriz de Covariancia P)
static void inverterMatriz3x3(const double A[3][3], double inv[3][3]) {
    double det = A[0][0]*(A[1][1]*A[2][2] - A[1][2]*A[2][1])
               - A[0][1]*(A[1][0]*A[2][2] - A[1][2]*A[2][0])
               + A[0][2]*(A[1][0]*A[2][1] - A[1][1]*A[2][0]);
    inv[0][0] =  (A[1][1]*A[2][2] - A[1][2]*A[2][1]) / det;
    inv[0][1] = -(A[0][1]*A[2][2] - A[0][2]*A[2][1]) / det;
    inv[0][2] =  (A[0][1]*A[1][2] - A[0][2]*A[1][1]) / det;
    inv[1][0] = -(A[1][0]*A[2][2] - A[1][2]*A[2][0]) / det;
    inv[1][1] =  (A[0][0]*A[2][2] - A[0][2]*A[2][0]) / det;
    inv[1][2] = -(A[0][0]*A[1][2] - A[0][2]*A[1][0]) / det;
    inv[2][0] =  (A[1][0]*A[2][1] - A[1][1]*A[2][0]) / det;
    inv[2][1] = -(A[0][0]*A[2][1] - A[0][1]*A[2][0]) / det;
    inv[2][2] =  (A[0][0]*A[1][1] - A[0][1]*A[1][0]) / det;
}

IPE::GaussNewtonExp1Result IPE::ajustarExponencialExp1(
    const std::string& material,
    const std::vector<double>& tempo,
    const std::vector<double>& temp_amostra,
    const std::vector<double>& temp_controle,
    double t_corte
) {
    GaussNewtonExp1Result res{};
    res.material = material;
    res.t0_recorte = t_corte;

    std::vector<double> ctrl_iso;
    for (size_t i = 0; i < tempo.size(); ++i) {
        if (tempo[i] >= t_corte) {
            res.t_iso.push_back(tempo[i]);
            res.y_iso.push_back(temp_amostra[i]);
            ctrl_iso.push_back(temp_controle[i]);
        }
    }
    res.N_recorte = res.t_iso.size();

    // 1. Caracterizacao do ruido pelo canal Controle (Beck Cap. 6)
    double media_ctrl = std::accumulate(ctrl_iso.begin(), ctrl_iso.end(), 0.0) / res.N_recorte;
    double var_ctrl = 0.0;
    for (double c : ctrl_iso) var_ctrl += (c - media_ctrl) * (c - media_ctrl);
    var_ctrl /= (res.N_recorte - 1);
    res.sigma_controle = std::sqrt(var_ctrl);

    // Chute inicial fisicamente coerente: [T_inf, T0 - T_inf, tau]
    double beta[3] = {media_ctrl, res.y_iso.front() - media_ctrl, 80.0};

    // 2. Iteracoes de Gauss-Newton para OLS (Beck Cap. 7)
    for (int iter = 0; iter < 50; ++iter) {
        double XTX[3][3] = {}, XTr[3] = {}, d_beta[3] = {};
        for (size_t i = 0; i < res.N_recorte; ++i) {
            double dt = res.t_iso[i] - t_corte;
            double e_term = std::exp(-dt / beta[2]);
            double eta = beta[0] + beta[1] * e_term;
            double r = res.y_iso[i] - eta;

            double X_row[3] = {1.0, e_term, beta[1] * (dt / (beta[2] * beta[2])) * e_term};
            for (int a = 0; a < 3; ++a) {
                XTr[a] += X_row[a] * r;
                for (int b = 0; b < 3; ++b) XTX[a][b] += X_row[a] * X_row[b];
            }
        }
        resolverSistema3x3(XTX, XTr, d_beta);
        double norm = 0.0;
        for (int j = 0; j < 3; ++j) { beta[j] += d_beta[j]; norm += d_beta[j] * d_beta[j]; }
        if (std::sqrt(norm) < 1e-8) break;
    }

    for (int j = 0; j < 3; ++j) res.beta_ols[j] = beta[j];

    // Curvas ajustadas, residuos e sensibilidade
    res.y_hat_ols.resize(res.N_recorte);
    res.residuals_ols.resize(res.N_recorte);
    res.sens_tau.resize(res.N_recorte);
    res.S_ols = 0.0;
    double XTX_final[3][3] = {};

    for (size_t i = 0; i < res.N_recorte; ++i) {
        double dt = res.t_iso[i] - t_corte;
        double e_term = std::exp(-dt / beta[2]);
        res.y_hat_ols[i] = beta[0] + beta[1] * e_term;
        res.residuals_ols[i] = res.y_iso[i] - res.y_hat_ols[i];
        res.S_ols += res.residuals_ols[i] * res.residuals_ols[i];
        res.sens_tau[i] = beta[1] * (dt / (beta[2] * beta[2])) * e_term;

        double X_row[3] = {1.0, e_term, res.sens_tau[i]};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) XTX_final[a][b] += X_row[a] * X_row[b];
    }

    res.s2_ols = res.S_ols / (res.N_recorte - 3);
    double invXTX[3][3] = {};
    inverterMatriz3x3(XTX_final, invXTX);
    for (int j = 0; j < 3; ++j) res.sigma_beta_ols[j] = std::sqrt(res.s2_ols * invXTX[j][j]);

    // 3. Estimacao WLS (Gauss-Markov ponderado por W_ii = 1 / sigma_controle^2)
    // Como W = (1/sigma_ctrl^2)*I, os parametros WLS coincidem com OLS, mas a covariancia
    // dos parametros usa a variancia a priori do sensor (sigma_controle^2) conforme Beck Cap. 6
    for (int j = 0; j < 3; ++j) {
        res.beta_wls[j] = res.beta_ols[j];
        res.sigma_beta_wls[j] = std::sqrt(var_ctrl * invXTX[j][j]);
    }
    res.S_wls = res.S_ols / var_ctrl;
    res.y_hat_wls = res.y_hat_ols;

    return res;
}

IPE::MaterialProps IPE::calcularPropriedadesMaterial(
    const std::string& nome, double D_mm, double H_mm,
    double k_WmK, double rho_kgm3, double cp_JkgK, double tau_est
) {
    const double pi = 3.14159265358979323846;
    MaterialProps m{};
    m.nome = nome;
    m.D_mm = D_mm;
    m.H_mm = H_mm;
    m.V_mm3 = (pi * D_mm * D_mm / 4.0) * H_mm;
    m.As_mm2 = (pi * D_mm * H_mm) + 2.0 * (pi * D_mm * D_mm / 4.0);
    m.Lc_mm = m.V_mm3 / m.As_mm2;
    m.k_WmK = k_WmK;
    m.rho_kgm3 = rho_kgm3;
    m.cp_JkgK = cp_JkgK;
    m.tau_est = tau_est;

    double Lc_m = m.Lc_mm * 1e-3;
    m.h_conv = (rho_kgm3 * cp_JkgK * Lc_m) / tau_est;
    m.Bi = (m.h_conv * Lc_m) / k_WmK;
    return m;
}

// Interpolacao linear das propriedades do ar seco (1 atm) para T_m em graus Celsius
static void obterPropriedadesAr(double Tm_C, double& rho, double& cp, double& nu, double& k) {
    // Tabela: T(C), rho(kg/m3), cp(J/kg.K), nu(m2/s), k(W/m.K)
    const double T_tab[]   = {75.0,    80.0,    85.0,    90.0,    95.0};
    const double rho_tab[] = {1.014,   1.000,   0.986,   0.972,   0.958};
    const double cp_tab[]  = {1009.0,  1009.5,  1010.0,  1010.5,  1011.0};
    const double nu_tab[]  = {20.55e-6,21.09e-6,21.63e-6,22.17e-6,22.72e-6};
    const double k_tab[]   = {0.0299,  0.0303,  0.0307,  0.0310,  0.0314};

    int idx = 0;
    for (int i = 0; i < 3; ++i) {
        if (Tm_C >= T_tab[i] && Tm_C <= T_tab[i+1]) {
            idx = i;
            break;
        }
    }
    double frac = (Tm_C - T_tab[idx]) / (T_tab[idx+1] - T_tab[idx]);
    rho = rho_tab[idx] + frac * (rho_tab[idx+1] - rho_tab[idx]);
    cp  = cp_tab[idx]  + frac * (cp_tab[idx+1]  - cp_tab[idx]);
    nu  = nu_tab[idx]  + frac * (nu_tab[idx+1]  - nu_tab[idx]);
    k   = k_tab[idx]   + frac * (k_tab[idx+1]   - k_tab[idx]);
}

IPE::ResultadoExp2 IPE::resolverExperimento2(const std::vector<IPE::EnsaioExp2>& dados_brutos) {
    ResultadoExp2 res;
    res.ensaios = dados_brutos;
    res.Pr = 0.707;

    const double D = 0.100;                     // Diametro interno (100 mm = 0.10 m)
    const double L = 1.110;                     // Comprimento de troca (1110 mm = 1.11 m)
    const double At = M_PI * D * D / 4.0;       // Area transversal (m2)
    const double As = M_PI * D * L;             // Area superficial interna (m2)
    const double Pr_termo = std::pow(res.Pr, 1.0 / 3.0);

    size_t N = res.ensaios.size();
    std::vector<double> lnRe(N), lnNu_norm(N);

    // 1. Calculo das grandezas termicas e adimensionais por ensaio
    for (size_t i = 0; i < N; ++i) {
        auto& e = res.ensaios[i];
        e.T_m = 0.5 * (e.T_e + e.T_s);
        obterPropriedadesAr(e.T_m, e.rho, e.cp, e.nu, e.k);

        // Vazao volumetrica pela placa de orificio: V_dot = 102.5 * sqrt(dP_mBar) [m3/h]
        e.V_dot_m3h = 102.5 * std::sqrt(e.dP_mBar);
        double V_dot_m3s = e.V_dot_m3h / 3600.0;

        e.V_vel = V_dot_m3s / At;
        e.m_dot = e.rho * V_dot_m3s;
        e.Q_dot = e.m_dot * e.cp * (e.T_e - e.T_s);

        double dT1 = e.T_e - e.T_sup;
        double dT2 = e.T_s - e.T_sup;
        e.dT_lm = (dT1 - dT2) / std::log(dT1 / dT2);

        e.h_exp = e.Q_dot / (As * e.dT_lm);
        e.Re = (e.V_vel * D) / e.nu;
        e.Nu_exp = (e.h_exp * D) / e.k;

        lnRe[i] = std::log(e.Re);
        lnNu_norm[i] = std::log(e.Nu_exp / Pr_termo);
    }

    // 2. Estimativa Inicial via OLS Linearizado: ln(Nu / Pr^(1/3)) = ln(C) + n * ln(Re)
    double sumX = 0.0, sumY = 0.0, sumXX = 0.0, sumXY = 0.0;
    for (size_t i = 0; i < N; ++i) {
        sumX  += lnRe[i];
        sumY  += lnNu_norm[i];
        sumXX += lnRe[i] * lnRe[i];
        sumXY += lnRe[i] * lnNu_norm[i];
    }
    res.n_ols = (N * sumXY - sumX * sumY) / (N * sumXX - sumX * sumX);
    double lnC = (sumY - res.n_ols * sumX) / N;
    res.C_ols = std::exp(lnC);

    // 3. Refinamento Nao-Linear por Gauss-Newton: eta_i(C, n) = C * Re_i^n * Pr^(1/3)
    double C = res.C_ols;
    double n = res.n_ols;
    double P00 = 0.0, P01 = 0.0, P11 = 0.0;

    for (int iter = 0; iter < 50; ++iter) {
        double XtX00 = 0.0, XtX01 = 0.0, XtX11 = 0.0;
        double Xtr0 = 0.0, Xtr1 = 0.0;

        for (size_t i = 0; i < N; ++i) {
            double Re_i = res.ensaios[i].Re;
            double Re_n = std::pow(Re_i, n);
            double eta  = C * Re_n * Pr_termo;
            double r_i  = res.ensaios[i].Nu_exp - eta;

            // Sensibilidades: d(eta)/dC e d(eta)/dn
            double J0 = Re_n * Pr_termo;
            double J1 = C * Re_n * std::log(Re_i) * Pr_termo;

            XtX00 += J0 * J0;
            XtX01 += J0 * J1;
            XtX11 += J1 * J1;
            Xtr0  += J0 * r_i;
            Xtr1  += J1 * r_i;
        }

        double det = XtX00 * XtX11 - XtX01 * XtX01;
        P00 =  XtX11 / det;
        P01 = -XtX01 / det;
        P11 =  XtX00 / det;

        double dC = P00 * Xtr0 + P01 * Xtr1;
        double dn = P01 * Xtr0 + P11 * Xtr1;

        C += dC;
        n += dn;
        if (std::abs(dC) < 1e-10 && std::abs(dn) < 1e-10) break;
    }

    res.C_gn = C;
    res.n_gn = n;

    double S = 0.0;
    for (size_t i = 0; i < N; ++i) {
        auto& e = res.ensaios[i];
        e.Nu_est = res.C_gn * std::pow(e.Re, res.n_gn) * Pr_termo;
        e.residuo = e.Nu_exp - e.Nu_est;
        S += e.residuo * e.residuo;
    }

    res.s2 = S / (N - 2);
    res.sigma_C = std::sqrt(res.s2 * P00);
    res.sigma_n = std::sqrt(res.s2 * P11);

    return res;
}

IPE::SeriePIV IPE::loadSeriePIV(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Erro ao abrir o arquivo PIV: " + filepath);
    }

    SeriePIV dados;
    std::string line;

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');

        std::stringstream ss(line);
        int snap;
        double t, v;
        // Ignora automaticamente a linha de cabecalho textual
        if (ss >> snap >> t >> v) {
            dados.snapshot.push_back(snap);
            dados.tempo.push_back(t);
            dados.V.push_back(v);
        }
    }
    return dados;
}

IPE::RuidoPIVResults IPE::analisarRuidoPIV(const std::vector<double>& V, size_t max_lag, size_t n_bins) {
    if (V.size() <= 2) {
        throw std::invalid_argument("Serie PIV insuficiente para analise estatistica.");
    }

    RuidoPIVResults res{};
    res.N = V.size();

    // 1. Matriz de Sensibilidade X = [1, 1, ..., 1]^T => X^T * X = N
    res.XTX = static_cast<double>(res.N);

    // 2. Estimador OLS: beta1_ols = (X^T X)^(-1) X^T Y = media amostral
    double soma_Y = std::accumulate(V.begin(), V.end(), 0.0);
    res.beta1_ols = soma_Y / res.XTX;

    // 3. Residuos e Variancia nao-viesada do ruido (p = 1 parametro)
    res.residuals.resize(res.N);
    res.S_ols = 0.0;
    for (size_t i = 0; i < res.N; ++i) {
        res.residuals[i] = V[i] - res.beta1_ols;
        res.S_ols += res.residuals[i] * res.residuals[i];
    }

    res.s2_ruido = res.S_ols / (res.N - 1);
    res.sigma_ruido = std::sqrt(res.s2_ruido);
    res.var_beta1_ols = res.s2_ruido / res.XTX;

    auto minmax = std::minmax_element(res.residuals.begin(), res.residuals.end());
    res.min_res = *minmax.first;
    res.max_res = *minmax.second;

    // 4. Estimador WLS (Gauss-Markov com variancia local por blocos de 30 quadros = 0.25s)
    const size_t bloco = 30;
    std::vector<double> pesos(res.N, 1.0);
    for (size_t inicio = 0; inicio < res.N; inicio += bloco) {
        size_t fim = std::min(inicio + bloco, res.N);
        size_t m = fim - inicio;
        if (m < 2) continue;

        double media_bloco = 0.0;
        for (size_t i = inicio; i < fim; ++i) media_bloco += V[i];
        media_bloco /= m;

        double var_bloco = 0.0;
        for (size_t i = inicio; i < fim; ++i) {
            double d = V[i] - media_bloco;
            var_bloco += d * d;
        }
        var_bloco /= (m - 1);
        double w_bloco = (var_bloco > 1e-12) ? (1.0 / var_bloco) : 1.0;

        for (size_t i = inicio; i < fim; ++i) pesos[i] = w_bloco;
    }

    double XTWX = 0.0;
    double XTWY = 0.0;
    for (size_t i = 0; i < res.N; ++i) {
        XTWX += pesos[i];
        XTWY += pesos[i] * V[i];
    }
    res.beta1_wls = XTWY / XTWX;
    res.var_beta1_wls = 1.0 / XTWX;

    // 5. Funcao de Autocorrelacao r_k (Beck & Arnold, Secao 6.9)
    res.autocorrelacao.resize(max_lag, 0.0);
    for (size_t k = 1; k <= max_lag; ++k) {
        double num = 0.0;
        for (size_t i = 0; i < res.N - k; ++i) {
            num += res.residuals[i] * res.residuals[i + k];
        }
        res.autocorrelacao[k - 1] = num / res.S_ols;
    }

    // 6. Histograma dos Residuos (Diagnostico de Normalidade)
    res.histograma.resize(n_bins);
    double largura = (res.max_res - res.min_res) / n_bins;
    if (largura < 1e-12) largura = 1.0;

    for (size_t b = 0; b < n_bins; ++b) {
        res.histograma[b].centro = res.min_res + (b + 0.5) * largura;
        res.histograma[b].contagem = 0;
    }
    for (double e : res.residuals) {
        size_t idx = static_cast<size_t>((e - res.min_res) / largura);
        if (idx >= n_bins) idx = n_bins - 1;
        res.histograma[idx].contagem++;
    }

    // 5. Estratificacao temporal fixa em janelas de 12 quadros (0,10 s)
    res.tamanho_estrato = 12;
    res.num_estratos = res.N / res.tamanho_estrato;
    res.N_estratificado = res.num_estratos * res.tamanho_estrato;
    res.S_pooled = 0.0;

    std::vector<double> res_estrato(res.N_estratificado, 0.0);
    for (size_t k = 0; k < res.num_estratos; ++k) {
        size_t ini = k * res.tamanho_estrato;
        double soma_local = 0.0;
        for (size_t j = 0; j < res.tamanho_estrato; ++j) {
            soma_local += V[ini + j];
        }
        double media_local = soma_local / res.tamanho_estrato;
        for (size_t j = 0; j < res.tamanho_estrato; ++j) {
            double e_loc = V[ini + j] - media_local;
            res_estrato[ini + j] = e_loc;
            res.S_pooled += e_loc * e_loc;
        }
    }

    res.s2_pooled = res.S_pooled / static_cast<double>(res.N_estratificado - res.num_estratos);
    res.sigma_estrato = std::sqrt(res.s2_pooled);
    res.reducao_variancia_pct = 100.0 * (1.0 - (res.s2_pooled / res.s2_ruido));

    // Autocorrelacao dos residuos intra-estrato (lags 1..max_lag)
    res.autocorrelacao_estrato.resize(max_lag, 0.0);
    for (size_t lag = 1; lag <= max_lag; ++lag) {
        double num = 0.0;
        for (size_t i = 0; i < res.N_estratificado - lag; ++i) {
            num += res_estrato[i] * res_estrato[i + lag];
        }
        res.autocorrelacao_estrato[lag - 1] = num / res.S_pooled;
    }
    res.r1_estrato = res.autocorrelacao_estrato.empty() ? 0.0 : res.autocorrelacao_estrato[0];

    return res;
}