#include "ReportGenerator.h"
#include <fstream>
#include <iomanip>
#include <cstdlib>
#include <cmath>
#include <sstream>

// Função auxiliar para formatar números em notação científica para LaTeX

static std::string formatarCientificoLatex(double valor, int casasDecimais = 2) {
    if (valor == 0.0) return "0";
    int expoente = static_cast<int>(std::floor(std::log10(std::abs(valor))));
    double mantissa = valor / std::pow(10.0, expoente);

    std::ostringstream ss;
    ss << std::fixed << std::setprecision(casasDecimais) << mantissa
       << " \\times 10^{" << expoente << "}";
    return ss.str();
}

    void ReportGenerator::generatePDF(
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
        bool incluirCodigoNoApendice
    )

{

    std::ofstream tex(filename + ".tex");
    size_t n = x.size();

    tex << R"TEX(\documentclass[12pt,a4paper]{report}
\usepackage[brazilian]{babel}
\usepackage{geometry}

% Pacotes matematicos e fontes
\usepackage{amsmath, amssymb, amsfonts, bm}

% Controle de layout, figuras e titulos sem quebra orfa
\usepackage{graphicx}
\graphicspath{ {/Users/marcobanionis/Documents/Pos_Graduacao/Recursos_LaTeX/} }
\usepackage{float}
\usepackage[raggedright]{titlesec}
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
\usepackage{listings}
\usepackage{pdfpages}

\lstset{
    inputencoding=utf8,
    extendedchars=true,
    literate={á}{{\'a}}1 {à}{{\`a}}1 {ã}{{\~a}}1 {â}{{\^a}}1
             {é}{{\'e}}1 {ê}{{\^e}}1 {í}{{\'i}}1 {ó}{{\'o}}1
             {õ}{{\~o}}1 {ô}{{\^o}}1 {ú}{{\'u}}1 {ç}{{\c{c}}}1
             {Á}{{\'A}}1 {Ã}{{\~A}}1 {É}{{\'E}}1 {Í}{{\'I}}1
             {Ó}{{\'O}}1 {Ú}{{\'U}}1 {Ç}{{\c{C}}}1
}

\usepackage[colorlinks=true, allcolors=blue]{hyperref}

\begin{document}

\begin{titlepage}
    \centering
    
    % --- CABEÇALHO COM OS 2 LOGOS ALINHADOS ---
    \noindent
    \begin{minipage}[c]{0.45\textwidth}
        \raggedright
        \includegraphics[height=2.2cm, keepaspectratio]{logo_instituicao.png}
    \end{minipage}
    \hfill
    \begin{minipage}[c]{0.45\textwidth}
        \raggedleft
        \includegraphics[height=2.2cm, keepaspectratio]{logo_capes.png}
    \end{minipage}
    
    \vspace{1.0cm}
    
    % --- IDENTIFICAÇÃO INSTITUCIONAL ---
    {\LARGE \textbf{PONTIFÍCIA UNIVERSIDADE CATÓLICA DO PARANÁ}\par}\vspace{2.5cm}
    {\normalsize Programa de Pós-Graduação em Engenharia Mecânica (Mestrado)}\\[2.5cm]
    
    % --- DISCIPLINA E TÍTULO DO RELATÓRIO ---
    {\large Disciplina: Identificação de Parâmetros em Engenharia}\\[0.5cm]
    {\LARGE \textbf{Relatório Final: Listas de Exercícios, Atividades Experimentais e Trabalho}\par}\vspace{2.5cm}
    
    % --- DADOS DO DISCENTE E DOCENTE ---
    \begin{flushright}
    \begin{minipage}{0.52\textwidth}
        \textbf{Aluno:} Marco Aurélio Banionis \\
        \textbf{Matrícula:} 40142637 \\
        \textbf{Professor:} Prof. Dr. Luís Mauro Moura
    \end{minipage}
\end{flushright}
    
    \vfill
    
    % --- LOCAL E ANO ---
    {\normalsize Curitiba -- PR \\ 2026}
\end{titlepage}

\tableofcontents
\pagenumbering{roman}
\newpage
\pagenumbering{arabic}

\chapter{Listas de Exercícios}
Os exercícios e formulações apresentados neste capítulo foram extraídos de \cite{Beck1977}.

\section{Exercise 5.9 (Beck, 1977, p. 206)}
\textbf{Problem Statement:} The following values have been reported for a certain set of experiments.

\begin{table}[htbp]
    \centering
    \begin{tabular}{l *{)TEX" << n << R"TEX(}{c}}
        \hline
        $i$ )TEX";

    for (size_t i = 0; i < n; ++i) tex << "& " << (i + 1) << " ";
    tex << "\\\\ \\hline\n        $X_i$ ";
    for (size_t i = 0; i < n; ++i) tex << "& " << std::fixed << std::setprecision(0) << x[i] << " ";
    tex << "\\\\\n        $Y_i$ ";
    for (size_t i = 0; i < n; ++i) tex << "& " << std::fixed << std::setprecision(3) << y[i] << " ";
    tex << R"TEX(\\ \hline
    \end{tabular}
    \caption{Experimental data for parameters identification.}
    \label{tab:dados_experimentais}
\end{table}

\subsection{5.9 (a)} 

Estimate $b_0$ and $b_1$ for the model $Y_i = \beta_0 + \beta_1 X_i + \epsilon_i$.

\[ b_0 = \bar{Y} - b_1\bar{X}, \qquad b_1 = \frac{\sum(X_i-\bar{X})Y_i}{\sum(X_i-\bar{X})^2} \]
)TEX";

    // Resultados calculados automaticamente pelo C++ (sem mostrar código!)
    tex << std::fixed << std::setprecision(0) << "\\[ \\bar{X} = " << res.mean_x << " \\]\n";
    tex << std::setprecision(15) << "\\[ \\bar{Y} = " << res.mean_y << " \\]\n";
    tex << "\\begin{align*}\n"
        << "    b_1 &= \\frac{" << std::setprecision(2) << res.numerator << "}{" << std::setprecision(0) << res.denominator << "} = " << std::setprecision(9) << res.b1 << " \\\\\n"
        << "    b_0 &= " << std::setprecision(15) << res.mean_y << " - " << std::setprecision(9) << res.b1 << " \\cdot " << std::setprecision(0) << res.mean_x << " = " << std::setprecision(6) << res.b0 << "\n"
        << "\\end{align*}\n";

    // Item (b) - Variâncias
    tex << R"TEX(

\subsection{5.9 (b)} 

Estimates variances for $b_0$ and $b_1$.

\[ V(b_0) = \frac{\sigma^2 \sum X_i^2}{\Delta}, \qquad V(b_1) = \frac{n \sigma^2}{\Delta} \]
Where $\Delta = n \sum_{i=1}^{n} (X_i-\bar{X})^2$ and $s^2 = \frac{S}{n-p}$ with $S = \sum_{i=1}^{n}(Y_i-\hat{Y}_i)^2$.
)TEX";

    tex << "\\begin{align*}\n"
        << "    S &= " << formatarCientificoLatex(res.S, 2) << " \\\\\n"
        << "    s^2 &= " << formatarCientificoLatex(res.s2, 2) << " \\\\\n"
        << "    V(b_0) &= " << formatarCientificoLatex(res.var_b0, 2) << " \\\\\n"
        << "    V(b_1) &= " << formatarCientificoLatex(res.var_b1, 2) << " \\\\\n"
        << "\\end{align*}\n";

        // Tabela de Y_hat e Residuos
    tex << "\\begin{table}[htbp]\n\\centering\n\\setlength{\\tabcolsep}{4pt}\n\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{l *{" << n << "}{c}}\n\\hline\n$i$ ";
    for (size_t i = 0; i < n; ++i) tex << "& " << (i + 1) << " ";
    tex << "\\\\ \\hline\n$X_i$ ";
    for (size_t i = 0; i < n; ++i) tex << "& " << std::fixed << std::setprecision(0) << x[i] << " ";
    tex << "\\\\\n$\\hat{Y}_i$ ";
    for (size_t i = 0; i < n; ++i) tex << "& " << std::fixed << std::setprecision(3) << res.y_hat[i] << " ";
    tex << "\\\\\n$\\epsilon_i$ ";
    for (size_t i = 0; i < n; ++i) {
        tex << "& $" << formatarCientificoLatex(res.residuals[i], 2) << "$ ";
    }
    tex << "\\\\ \\hline\n\\end{tabular}}\n\\caption{Fitted values ($\\hat{Y}_i$) and residuals ($\\epsilon_i$).}\n\\label{tab:ajustados}\n\\end{table}\n";

    // Item (c) - Gráfico nativo em pgfplots gerado com os dados do C++
    tex << R"TEX(

\subsection{5.9 (c)} 

Calculate $\epsilon_i$ and plot.

\begin{figure}[htbp]
    \centering
    \begin{tikzpicture}
        \begin{axis}[
            width=11cm, height=6cm,
            xlabel={$X_i$}, ylabel={Residual $\epsilon_i = Y_i - \hat{Y}_i$},
            grid=major,
            zeroline/.style={red, dashed}
        ]
        \addplot[only marks, mark=*, blue] coordinates {
)TEX";

    for (size_t i = 0; i < n; ++i) {
        tex << "            (" << std::fixed << std::setprecision(0) << x[i] << ", " 
            << std::setprecision(7) << res.residuals[i] << ")\n";
    }

    tex << R"TEX(        };
        \addplot[red, dashed, domain=35:105] {0};
        \end{axis}
    \end{tikzpicture}
    \caption{Residuals plot for Exercise 5.9.}
\end{figure}

\section{Exercício 5.16 (Beck, 1977, p. 207)}

\textbf{Problem Statement:} The temperature of a fluid flowing over a plate is nearly linear near the plate. 
Let Y be proportional to the temperature and X be the distance from the wall. The following results are obtained:

\begin{gather*}
\bar{X} = 0.05, \qquad \sum(X_i - \bar{X})^2 = 0.016, \qquad \bar{Y}= 300, \\[6pt]
\sum(X_i - \bar{X})(Y_i - \bar{Y}) = 80, \qquad \sum (Y_i - \bar{Y})^2 = 8320, \qquad \sum (\hat{Y_i} - \bar{Y})^2 = 8100
\end{gather*}

Assume that the model $Y_i = \beta_0 + \beta_1 X_i + \epsilon_i$, and the standard assumptions apply.

\subsection{5.16 (a)}

Estimate $b_0$ and $b_1$

\[
b_1 = \frac{\sum(X_i - \bar{X})(Y_i - \bar{Y})}{\sum(X_i - \bar{X})^2} = \frac{80}{0{,}016} = 5000
\]
\[
b_0 = \bar{Y} - b_1 \bar{X} = 300 - 5000(0{,}05) = 50
\]

\subsection{5.16 (b)}

Prepare the analysis of variance table.

\begin{table}[H]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{l c c c c}
\hline
\textbf{Fonte de Varia\c{c}\~{a}o} & \textbf{Soma dos Quadrados (SQ)} & \textbf{Graus de Liberdade (gl)} & \textbf{Quadrado M\'{e}dio (QM)} & \textbf{Estat\'{\i}stica $F$} \\ \hline
Regress\~{a}o ($b_1 \mid b_0$) & $8100$ & $1$ & $8100$ & $F = \frac{8100}{220/(n-2)} = 36{,}82(n-2)$ \\
Res\'{\i}duo (Erro) & $220$ & $n - 2$ & $s^2 = \frac{220}{n - 2}$ & --- \\ \hline
\textbf{Total (Corrigido pela M\'{e}dia)} & $\mathbf{8320}$ & $\mathbf{n - 1}$ & --- & --- \\ \hline
\end{tabular}}
\caption{Tabela de An\'{a}lise de Vari\^{a}ncia (ANOVA) para o Exerc\'{\i}cio 5.16.}
\label{tab:anova_5_16}
\end{table}

\section{Exercício 5.27 (Beck, 1977, p. 210)}

\textbf{Problem Statement:} The following are actual data obtained for the thermal conductivity $k$ of Pyrex. 
The temperature $T$ (in $K$) is related to the voltage (in $mVs$) by $T= 301.6 + 18.24 V$.

\begin{table}[H]
\centering
\begin{tabular}{c c c | c c c}
\hline
Test & $V_i$ (mV) & $k_i$ ($W  m^{-1} K^{-1}$) & Test & $V_i$ (mV) & $k_i$ ($W m^{-1} K^{-1}$) \\ \hline
)TEX";

    for (size_t i = 0; i < 10 && (i + 10) < ex5_27.X.size(); ++i) {
        size_t j = i + 10;
        tex << " " << (i + 1)
            << " & " << std::fixed << std::setprecision(2) << ex5_27.X[i]
            << " & " << std::fixed << std::setprecision(3) << ex5_27.Y[i]
            << " & " << (j + 1)
            << " & " << std::fixed << std::setprecision(2) << ex5_27.X[j]
            << " & " << std::fixed << std::setprecision(3) << ex5_27.Y[j]
            << " \\\\\n";
    }

    tex << R"TEX(\hline
\end{tabular}
\caption{Dados experimentais de tensão ($V_i$) e condutividade térmica ($k_i$).}
\label{tab:ex5_27}
\end{table}

For the model $k_i=\beta_0 + \beta_1 T_i$; find the estimates $b_0$ and $b_1$. 
Also find est. s.e.($b_0$), est. s.e.($b_1$), $s$, and $e_i$. Use the computer.

 )TEX";

    // Calculo automatico do Exercicio 5.27 usando IPE::calculate
    std::vector<double> T_527(ex5_27.X.size());
    for (size_t i = 0; i < ex5_27.X.size(); ++i) {
        T_527[i] = 301.6 + 18.24 * ex5_27.X[i];
    }
    IPE::Results res527 = IPE::calculate(T_527, ex5_27.Y);
    double s_527   = std::sqrt(res527.s2);
    double seb0_527 = std::sqrt(res527.var_b0);
    double seb1_527 = std::sqrt(res527.var_b1);

    tex << "Convertendo $T_i = 301{,}6 + 18{,}24 V_i$ ($\\text{K}$) e aplicando o estimador OLS (\\cite{Beck1977}):\n"
        << "\\begin{align*}\n"
        << "b_0 &= " << std::fixed << std::setprecision(5) << res527.b0 << " \\; \\text{W/(m}\\cdot\\text{K)}, \\qquad \\text{est. s.e.}(b_0) = " << seb0_527 << " \\\\\n"
        << "b_1 &= " << formatarCientificoLatex(res527.b1, 3) << " \\; \\text{W/(m}\\cdot\\text{K}^2\\text{)}, \\qquad \\text{est. s.e.}(b_1) = " << formatarCientificoLatex(seb1_527, 3) << " \\\\\n"
        << "s &= \\sqrt{s^2} = " << std::fixed << std::setprecision(5) << s_527 << " \\; \\text{W/(m}\\cdot\\text{K)}\n"
        << "\\end{align*}\n\n";

    // Tabela de residuos e_i (Tests 1-10 e 11-20 lado a lado)
    tex << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n"
        << "\\begin{tabular}{c c c c | c c c c}\n\\hline\n"
        << "Test & $T_i$ [K] & $\\hat{k}_i$ & $e_i$ & Test & $T_i$ [K] & $\\hat{k}_i$ & $e_i$ \\\\ \\hline\n";
    for (size_t i = 0; i < 10 && (i + 10) < T_527.size(); ++i) {
        size_t j = i + 10;
        tex << (i + 1) << " & " << std::fixed << std::setprecision(2) << T_527[i]
            << " & " << std::setprecision(4) << res527.y_hat[i]
            << " & $" << formatarCientificoLatex(res527.residuals[i], 2) << "$"
            << " & " << (j + 1) << " & " << std::setprecision(2) << T_527[j]
            << " & " << std::setprecision(4) << res527.y_hat[j]
            << " & $" << formatarCientificoLatex(res527.residuals[j], 2) << "$ \\\\\n";
    }
    tex << "\\hline\n\\end{tabular}}\n\\caption{Temperaturas convertidas, condutividades ajustadas e res\\'{i}duos ($e_i = k_i - \\hat{k}_i$).}\n\\end{table}\n\n";

tex << R"TEX(

\section{Exercício 5.29 (Beck, 1977, p. 211)}

\textbf{Problem Statement:} The Moody chart provides the following data for the friction factor $f_{\text{DW}}$ as a function of the 
Reynolds number $Re$ for a roughness ratio $\frac {\epsilon}{D} = 0.0001$. Fit these data to an equation of the form 
$f_{\text{DW}} = c + d (Re)^m$ using the linear OLS method with $c$ set equal to $0.0118$. (Notice that $f_{\text{DW}}$ is approaching a 
constant for large values of $Re$.)

\begin{table}[H]
\centering
\begin{tabular}[t]{c c}
\hline
$\text{Re}$ & $f_{\text{DW}}$ \\ \hline
)TEX";

    for (size_t i = 0; i < 6 && i < ex5_29.X.size(); ++i) {
        int exp  = static_cast<int>(std::floor(std::log10(ex5_29.X[i])));
        int coef = static_cast<int>(std::round(ex5_29.X[i] / std::pow(10.0, exp)));
        tex << "$" << coef << " \\times 10^{" << exp << "}$ & "
            << std::fixed << std::setprecision(4) << ex5_29.Y[i] << " \\\\\n";
    }

    tex << R"TEX(\hline
\end{tabular}
\hspace{1.5cm}
\begin{tabular}[t]{c c}
\hline
$\text{Re}$ & $f_{\text{DW}}$ \\ \hline
)TEX";

    for (size_t i = 6; i < 10 && i < ex5_29.X.size(); ++i) {
        int exp  = static_cast<int>(std::floor(std::log10(ex5_29.X[i])));
        int coef = static_cast<int>(std::round(ex5_29.X[i] / std::pow(10.0, exp)));
        tex << "$" << coef << " \\times 10^{" << exp << "}$ & "
            << std::fixed << std::setprecision(4) << ex5_29.Y[i] << " \\\\\n";
    }

    tex << R"TEX(\hline
\end{tabular}
\caption{Dados experimentais do fator de atrito de Darcy-Weisbach ($f_{\text{DW}}$) em função de $\text{Re}$.}
\label{tab:ex5_29}
\end{table}

Let $log(f_{DW} - c)$ be the dependent variable and $logRe$ be the independent variable. Calculate also the residuals in 
terms of $f_{DW}-\hat{f}_{DW}$ and the relative residuals, $\frac{(f_{DW}-\hat{f}_{DW})}{\hat{f}_{DW}}$.

)TEX";

    // Calculo automatico do Exercicio 5.29 usando IPE::calculate
    const double c_529 = 0.0118;
    std::vector<double> logRe(ex5_29.X.size()), logF(ex5_29.X.size());
    for (size_t i = 0; i < ex5_29.X.size(); ++i) {
        logRe[i] = std::log10(ex5_29.X[i]);
        logF[i]  = std::log10(ex5_29.Y[i] - c_529);
    }
    IPE::Results res529 = IPE::calculate(logRe, logF);
    double d_hat = std::pow(10.0, res529.b0);
    double m_hat = res529.b1;

    tex << "Linearizando $\\log_{10}(f_{\\text{DW}} - 0{,}0118) = \\log_{10}(d) + m \\log_{10}(\\text{Re})$, obt\\^{e}m-se:\n"
        << "\\[ \\hat{d} = 10^{" << std::fixed << std::setprecision(4) << res529.b0 << "} = " << std::setprecision(4) << d_hat
        << ", \\qquad \\hat{m} = " << std::setprecision(4) << m_hat << " \\]\n\n";

    tex << "\\begin{table}[H]\n\\centering\n\\resizebox{\\textwidth}{!}{%\n"
        << "\\begin{tabular}{c c c c c}\n\\hline\n"
        << "$\\text{Re}$ & $f_{\\text{DW}}$ & $\\hat{f}_{\\text{DW}}$ & Res\\'{i}duo ($f_{\\text{DW}} - \\hat{f}_{\\text{DW}}$) & Res\\'{i}duo Relativo ($(f_{\\text{DW}} - \\hat{f}_{\\text{DW}})/\\hat{f}_{\\text{DW}}$) \\\\ \\hline\n";
    for (size_t i = 0; i < ex5_29.X.size(); ++i) {
        double f_hat   = c_529 + d_hat * std::pow(ex5_29.X[i], m_hat);
        double res_abs = ex5_29.Y[i] - f_hat;
        double res_rel = res_abs / f_hat;
        tex << "$" << formatarCientificoLatex(ex5_29.X[i], 0) << "$ & "
            << std::fixed << std::setprecision(4) << ex5_29.Y[i] << " & "
            << std::setprecision(4) << f_hat << " & $"
            << formatarCientificoLatex(res_abs, 2) << "$ & $"
            << std::setprecision(2) << (res_rel * 100.0) << "\\%$ \\\\\n";
    }
    tex << "\\hline\n\\end{tabular}}\n\\caption{Valores ajustados, res\\'{i}duos absolutos e relativos para $f_{\\text{DW}} = 0{,}0118 + \\hat{d}\\,\\text{Re}^{\\hat{m}}$.}\n\\end{table}\n\n";

tex << R"TEX(

\section{Exercício 6.2.1 (Beck, 1977, p. 236)}

\textbf{Problem Statement:} Give the components of the $X^TX$ and $X^TY$ matrices for the model.

Para o modelo polinomial $\eta_i = \beta_1 + \beta_2 t_i + \beta_3 t_i^2$, a $i$-\'{e}sima linha da matriz de sensibilidade $\mathbf{X}$ ($N \times 3$) \'{e} dada por $\mathbf{X}_i = \begin{bmatrix} 1 & t_i & t_i^2 \end{bmatrix}$. Logo, os produtos matriciais $\mathbf{X}^T\mathbf{X}$ ($3 \times 3$) e $\mathbf{X}^T\mathbf{Y}$ ($3 \times 1$) s\~{a}o:
\[
\mathbf{X}^T\mathbf{X} = \begin{bmatrix}
N & \sum_{i=1}^{N} t_i & \sum_{i=1}^{N} t_i^2 \\[6pt]
\sum_{i=1}^{N} t_i & \sum_{i=1}^{N} t_i^2 & \sum_{i=1}^{N} t_i^3 \\[6pt]
\sum_{i=1}^{N} t_i^2 & \sum_{i=1}^{N} t_i^3 & \sum_{i=1}^{N} t_i^4
\end{bmatrix},
\qquad
\mathbf{X}^T\mathbf{Y} = \begin{bmatrix}
\sum_{i=1}^{N} Y_i \\[6pt]
\sum_{i=1}^{N} t_i Y_i \\[6pt]
\sum_{i=1}^{N} t_i^2 Y_i
\end{bmatrix}
\]

\chapter{Relatórios Experimentais}

\section{Experimento 1}

Neste experimento, dois corpos de prova cilíndricos (Alumínio e Cobre) com termopares internos foram submetidos a aquecimento seguido de resfriamento convectivo, monitorados simultaneamente com um sensor de referência (Controle). A validade do modelo físico de capacitância global exige que o número de Biot satisfaça $Bi = \frac{h L_c}{k} \ll 0{,}1$, garantindo temperatura espacialmente uniforme no interior de cada cilindro. Como demonstrado na Tabela~\ref{tab:materiais_exp1}, ambos os materiais apresentam $Bi \sim 10^{-4} \ll 0{,}1$, validando a lei exponencial $T(t) = \beta_1 + \beta_2 e^{-(t - t_0)/\beta_3}$ (onde $\beta_1 = T_\infty$, $\beta_2 = T_0 - T_\infty$ e $\beta_3 = \tau$ é a constante de tempo térmica).

\begin{table}[H]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{l c c c c c c c c}
\hline
\textbf{Material} & $D$ (mm) & $H$ (mm) & $V$ ($mm^3$) & $A_s$ ($mm^2$) & $L_c$ (mm) & $k$ ($W m^{-1} K^{-1}$) & $\hat{\tau}$ (s) & $Bi$ (-) \\ \hline
)TEX";

    for (const auto& m : {propAl, propCu}) {
        tex << m.nome << " & " << std::fixed << std::setprecision(1) << m.D_mm << " & " << m.H_mm
            << " & " << std::setprecision(1) << m.V_mm3 << " & " << m.As_mm2
            << " & " << std::setprecision(2) << m.Lc_mm
            << " & " << std::setprecision(0) << m.k_WmK
            << " & " << std::setprecision(2) << m.tau_est
            << " & $" << formatarCientificoLatex(m.Bi, 2) << "$ \\\\\n";
    }

    tex << R"TEX(\hline
\end{tabular}}
\caption{Dimens\~{o}es geométricas, propriedades térmicas e verificação de $\text{Bi} \ll 0{,}1$.}
\label{tab:materiais_exp1}
\end{table}

\subsection{Séries Experimentais Originais (Aquecimento e Resfriamento)}

% --- GRAFICO ORIGINAL: RESFRIAMENTO COMPLETO ANTES DO RECORTE ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Tempo (s)},
    ylabel={Temperatura ($^\circ$C)},
    title={Série Original Completa},
    grid=major,
    legend pos=north east
]
\addplot[thick, black] coordinates {
)TEX";
    for (size_t i = 0; i < exp1_resf.tempo.size(); i += 4)
        tex << "(" << std::fixed << std::setprecision(2) << exp1_resf.tempo[i] << "," << exp1_resf.controle[i] << ") ";
    tex << "};\n\\addlegendentry{Controle}\n\\addplot[thick, red] coordinates {\n";
    for (size_t i = 0; i < exp1_resf.tempo.size(); i += 4)
        tex << "(" << exp1_resf.tempo[i] << "," << exp1_resf.cobre[i] << ") ";
    tex << "};\n\\addlegendentry{Cobre}\n\\addplot[thick, blue] coordinates {\n";
    for (size_t i = 0; i < exp1_resf.tempo.size(); i += 4)
        tex << "(" << exp1_resf.tempo[i] << "," << exp1_resf.aluminio[i] << ") ";
    tex << "};\n\\addlegendentry{Alum\\'{i}nio}\n";
    tex << R"TEX(\addplot[dashed, thick, teal] coordinates {(31.5, 22) (31.5, 49)};
\addlegendentry{Corte $t_0 = 31{,}5\text{ s}$}
\end{axis}
\end{tikzpicture}
\caption{Histórico completo antes do isolamento do trecho convectivo ($t \ge 31{,}5\text{ s}$).}
\end{figure}

\subsection{Estimação Não-Linear de Gauss-Newton (OLS vs. WLS) e Matriz de Covari\^{a}ncia}
Aplicou-se o método iterativo de Gauss-Newton (\cite{Beck1977}, Cap.~7) sobre os dados isolados para $t \ge 31{,}5\text{ s}$. A vari\^{a}ncia experimental do sensor foi caracterizada diretamente pelas flutua\c{c}\~{o}es do canal \texttt{Controle} ($\hat{\sigma}_{\text{ctrl}} = )TEX"
    << std::fixed << std::setprecision(4) << gnCu.sigma_controle << R"TEX(^\circ\text{C}$), fundamentando a matriz de pesos $\mathbf{W} = \hat{\sigma}_{\text{ctrl}}^{-2}\mathbf{I}$ do estimador WLS (Gauss-Markov) e a matriz de covari\^{a}ncia dos par\^{a}metros $\mathbf{P}$.

\begin{table}[H]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{l c c c c}
\hline
\textbf{Material} & $\hat{\beta}_1 = T_\infty$ ($^\circ$C) & $\hat{\beta}_2 = \Delta T_0$ ($^\circ$C) & $\hat{\tau}_{\text{OLS}} \pm 1{,}96\sigma_{\text{OLS}}$ (s) & $\hat{\tau}_{\text{WLS}} \pm 1{,}96\sigma_{\text{WLS}}$ (s) \\ \hline
)TEX";

    for (const auto& gn : {gnAl, gnCu}) {
        tex << gn.material << " & " << std::fixed << std::setprecision(2) << gn.beta_ols[0]
            << " & " << gn.beta_ols[1]
            << " & $" << gn.beta_ols[2] << " \\pm " << 1.96 * gn.sigma_beta_ols[2] << "$"
            << " & $" << gn.beta_wls[2] << " \\pm " << 1.96 * gn.sigma_beta_wls[2] << "$"
            << " \\\\\n";
    }

    tex << R"TEX(\hline
\end{tabular}}
\caption{Par\^{a}metros estimados por Gauss-Newton e intervalos de confian\c{c}a de $95\%$ (Matriz $\mathbf{P}$).}
\label{tab:gauss_newton_exp1}
\end{table}

% --- GRAFICO ISOLADO (t >= 31.5s) COM AJUSTE GAUSS-NEWTON ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Tempo (s)},
    ylabel={Temperatura ($^\circ$C)},
    title={Trecho Isolado ($t \ge 31{,}5\text{ s}$) e Ajuste Não-Linear de Gauss-Newton},
    grid=major,
    legend pos=north east
]
\addplot[only marks, mark=*, mark size=0.6pt, red!70!black] coordinates {
)TEX";
    for (size_t i = 0; i < gnCu.t_iso.size(); i += 4)
        tex << "(" << std::fixed << std::setprecision(2) << gnCu.t_iso[i] << "," << gnCu.y_iso[i] << ") ";
    tex << "};\n\\addlegendentry{Cobre (Medido)}\n\\addplot[thick, red] coordinates {\n";
    for (size_t i = 0; i < gnCu.t_iso.size(); i += 4)
        tex << "(" << gnCu.t_iso[i] << "," << gnCu.y_hat_ols[i] << ") ";
    tex << "};\n\\addlegendentry{Cobre (Gauss-Newton)}\n\\addplot[only marks, mark=*, mark size=0.6pt, blue!70!black] coordinates {\n";
    for (size_t i = 0; i < gnAl.t_iso.size(); i += 4)
        tex << "(" << gnAl.t_iso[i] << "," << gnAl.y_iso[i] << ") ";
    tex << "};\n\\addlegendentry{Alum\\'{i}nio (Medido)}\n\\addplot[thick, blue] coordinates {\n";
    for (size_t i = 0; i < gnAl.t_iso.size(); i += 4)
        tex << "(" << gnAl.t_iso[i] << "," << gnAl.y_hat_ols[i] << ") ";
    tex << "};\n\\addlegendentry{Alum\\'{i}nio (Gauss-Newton)}\n";
    tex << R"TEX(\end{axis}
\end{tikzpicture}
\caption{Comparação entre dados isolados ($t \ge 31{,}5\text{ s}$) e modelo exponencial ajustado.}
\end{figure}

% --- GRAFICO DE SENSIBILIDADE E RESIDUOS ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5cm,
    xlabel={Tempo (s)},
    ylabel={Resíduo $e_i$ ($^\circ$C)},
    title={An\'{a}lise de Resíduos do Ajuste Não-Linear ($e_i = T_{\text{medido},i} - \hat{T}_i$)},
    grid=major,
    legend pos=north east
]
\addplot[thick, red] coordinates {
)TEX";
    for (size_t i = 0; i < gnCu.t_iso.size(); i += 4)
        tex << "(" << std::fixed << std::setprecision(2) << gnCu.t_iso[i] << "," << gnCu.residuals_ols[i] << ") ";
    tex << "};\n\\addlegendentry{Res\\'{i}duos Cobre}\n\\addplot[thick, blue] coordinates {\n";
    for (size_t i = 0; i < gnAl.t_iso.size(); i += 4)
        tex << "(" << gnAl.t_iso[i] << "," << gnAl.residuals_ols[i] << ") ";
    tex << "};\n\\addlegendentry{Res\\'{i}duos Alum\\'{i}nio}\n";
    tex << R"TEX(\addplot[black, dashed, domain=31.5:190] {0};
\end{axis}
\end{tikzpicture}
\caption{Resíduos ao longo do tempo para avaliação de adequação do modelo (\textit{Beck \& Arnold, Sec. 6.9}).}
\end{figure}

\section{Experimento 2}

\begin{equation} Nu = CRe^mPr^n \end{equation}
\begin{equation} \dot{m} c_p (t_e-T_s) = hA_s\Delta T_{em} \end{equation}
\begin{equation} Re = \frac{DV}{\nu} \end{equation}
\begin{equation} \dot{m} = \rho V A_t \text{ [kg/s]} \end{equation}
\begin{equation} \dot{V} = VA \end{equation}
\begin{equation} \Delta T_{em} = \frac{\Delta T_1 - \Delta T_2}{\ln \frac{\Delta T_1}{\Delta T_2}} \end{equation}

\begin{table}[H]
    \centering
    \begin{tabular}{c c c c c c}
        \hline
        Ensaio & $\Delta P$ (mBar) & $T_{\text{amb}}$ ($^\circ$C) & $T_e$ ($^\circ$C) & $T_{\text{sup}}$ ($^\circ$C) & $T_s$ ($^\circ$C) \\ \hline
    )TEX";

    for (size_t i = 0; i < exp2.delta_p.size(); ++i) {
        tex << "        " << (i + 1)
            << " & " << std::fixed << std::setprecision(1) << exp2.delta_p[i]
            << " & " << exp2.t_ambiente[i]
            << " & " << exp2.t_entrada[i]
            << " & " << exp2.t_superficie[i]
            << " & " << exp2.t_saida[i] << " \\\\\n";
    }

    tex << R"TEX(        \hline
    \end{tabular}
    \caption{Dados experimentais coletados para o Experimento 2.}
    \label{tab:experimento2}
\end{table}

    )TEX";

    // --- CONTINUACAO DA SECAO 2.2 (EXPERIMENTO 2) ---
    tex << "A vaz\\~{a}o volum\\'{e}trica de ar na placa de orif\\'{i}cio foi determinada pela rela\\c{c}\\~{a}o de calibra\\c{c}\\~{a}o da bancada "
        << "$\\dot{V} = 102{,}5\\sqrt{\\Delta P_{\\text{mBar}}}$ ($\\text{m}^3/\\text{h}$), em um tubo de di\\^{a}metro interno $D = 100\\text{ mm}$ "
        << "e comprimento de troca t\\'{e}rmica $L = 1110\\text{ mm}$ ($A_t = 7{,}85 \\times 10^{-3}\\text{ m}^2$ e $A_s = 0{,}3487\\text{ m}^2$). "
        << "As propriedades termof\\'{i}sicas do ar seco foram interpoladas na temperatura m\\'{e}dia de mistura $T_m = (T_e + T_s)/2$, adotando-se $Pr = 0{,}707$ e expoente $m = 1/3$.\n\n";

    // Tabela 2.4: Grandezas calculadas por ensaio
    tex << "\\begin{table}[htbp]\n\\centering\n\\setlength{\\tabcolsep}{4.5pt}\n\\resizebox{\\textwidth}{!}{%\n"
        << "\\begin{tabular}{c c c c c c c c c}\n\\hline\n"
        << "\\textbf{Ensaio} & $T_m$ ($^\\circ$C) & $\\dot{V}$ ($\\text{m}^3/\\text{h}$) & $V$ (m/s) & $\\dot{m}$ (kg/s) & $\\dot{Q}$ (W) & $h_{\\text{exp}}$ ($\\text{W/m}^2\\text{K}$) & $Re$ (-) & $Nu_{\\text{exp}}$ (-) \\\\ \\hline\n";
    for (const auto& e : resExp2.ensaios) {
        tex << e.id << " & " << std::fixed << std::setprecision(2) << e.T_m
            << " & " << std::setprecision(1) << e.V_dot_m3h
            << " & " << std::setprecision(2) << e.V_vel
            << " & " << std::setprecision(4) << e.m_dot
            << " & " << std::setprecision(1) << e.Q_dot
            << " & " << std::setprecision(2) << e.h_exp
            << " & $" << formatarCientificoLatex(e.Re, 2) << "$"
            << " & " << std::setprecision(2) << e.Nu_exp << " \\\\\n";
    }
    tex << "\\hline\n\\end{tabular}}\n"
        << "\\caption{Propriedades do escoamento, coeficiente convectivo e n\\'{u}meros adimensionais obtidos no Experimento 2.}\n"
        << "\\label{tab:resultados_exp2}\n\\end{table}\n\n";

    // Tabela 2.5: Parametros estimados C e n
    tex << "\\begin{table}[htbp]\n\\centering\n"
        << "\\resizebox{\\textwidth}{!}{%\n"
        << "\\begin{tabular}{l c c}\n\\hline\n"
        << "\\textbf{M\\'{e}todo de Estima\\c{c}\\~{a}o} & \\textbf{Par\\^{a}metro} $\\hat{C}$ & \\textbf{Expoente} $\\hat{n}$ \\\\ \\hline\n"
        << "OLS Linearizado ($\\ln Nu$ vs. $\\ln Re$) & " << std::fixed << std::setprecision(5) << resExp2.C_ols
        << " & " << std::setprecision(4) << resExp2.n_ols << " \\\\\n"
        << "Gauss-Newton N\\~{a}o-Linear ($\\pm 1{,}96\\sigma$) & $" << std::setprecision(5) << resExp2.C_gn << " \\pm " << 1.96 * resExp2.sigma_C
        << "$ & $" << std::setprecision(4) << resExp2.n_gn << " \\pm " << 1.96 * resExp2.sigma_n << "$ \\\\\n"
        << "Correla\\c{c}\\~{a}o Cl\\'{a}ssica (Colburn / Dittus-Boelter) & $0.02300$ & $0.8000$ \\\\\n"
        << "\\hline\n\\end{tabular}}\n"
        << "\\caption{Par\\^{a}metros identificados da correla\\c{c}\\~{a}o $Nu = C\\,Re^n\\,Pr^{1/3}$ e intervalos de confian\\c{c}a de 95\\%.}\n"
        << "\\label{tab:parametros_exp2}\n\\end{table}\n\n";

    // Figura 2.4: Grafico Nu x Re
    tex << "\\begin{figure}[htbp]\n\\centering\n\\begin{tikzpicture}\n\\begin{axis}[\n"
        << "    width=13cm, height=6cm,\n"
        << "    xlabel={N\\'{u}mero de Reynolds $Re$ (-)}, ylabel={N\\'{u}mero de Nusselt $Nu$ (-)},\n"
        << "    title={Correla\\c{c}\\~{a}o Experimental de Convec\\c{c}\\~{a}o For\\c{c}ada ($Nu = C\\,Re^n\\,Pr^{1/3}$)},\n"
        << "    grid=major, legend pos=north west\n]\n";

    // Pontos experimentais
    tex << "\\addplot[only marks, mark=*, blue, mark size=2.5pt] coordinates {\n";
    for (const auto& e : resExp2.ensaios) {
        tex << "    (" << e.Re << ", " << e.Nu_exp << ")\n";
    }
    tex << "};\n\\addlegendentry{Dados Experimentais ($Nu_{\\text{exp}}$)}\n";

    // Curva ajustada por Gauss-Newton
    tex << "\\addplot[red, thick, smooth, domain=24000:38000, samples=50] {"
        << resExp2.C_gn << " * (x^" << resExp2.n_gn << ") * " << std::pow(resExp2.Pr, 1.0/3.0) << "};\n"
        << "\\addlegendentry{Ajuste Gauss-Newton ($\\hat{C}=" << std::setprecision(4) << resExp2.C_gn << ",\\; \\hat{n}=" << std::setprecision(3) << resExp2.n_gn << "$)}\n";

    // Curva teorica classica
    tex << "\\addplot[black, dashed, thick, domain=24000:38000, samples=50] {0.023 * (x^0.8) * " << std::pow(resExp2.Pr, 1.0/3.0) << "};\n"
        << "\\addlegendentry{Correla\\c{c}\\~{a}o Cl\\'{a}ssica ($C=0{,}023,\\; n=0{,}8$)}\n";

    tex << "\\end{axis}\n\\end{tikzpicture}\n"
        << "\\caption{Compara\\c{c}\\~{a}o entre os valores experimentais de Nusselt, o ajuste n\\~{a}o-linear de Gauss-Newton e a correla\\c{c}\\~{a}o cl\\'{a}ssica.}\n"
        << "\\label{fig:nusselt_exp2}\n\\end{figure}\n\n";

tex << R"TEX(

\chapter{Trabalho Final}
\section{Caracterização Estatística do Ruído Experimental (Time-Resolved PIV)}

Nesta etapa, analisa-se a série temporal bruta da componente transversal de velocidade $V(t)$ extraída do ponto extremo $(L=0, C=0)$ do arquivo \texttt{Case\_p\_1p8.h5} ($N = 1794$ capturas a $120\text{ Hz}$, totalizando $14{,}94\text{ s}$). Na aus\^{e}ncia de uma equação física analítica fechada para a velocidade instant\^{a}nea em um \'{u}nico ponto isolado da esteira turbulenta, adota-se o modelo fenomenológico estacion\'{a}rio fundamentado em \cite{Beck1977}, \cite{Rodriguez_Asensio2026-qj} e \cite{Rodriguez-Asensio2026-dv}:
\begin{equation*}
Y_i = \beta_1 + \varepsilon_i, \qquad i = 1, 2, \dots, N
\end{equation*}

\subsection{Matriz de Sensibilidade, OLS e WLS (Gauss-Markov)}
Para o modelo de nível médio constante $\eta_i(\beta_1) = \beta_1$, a matriz de sensibilidade $\mathbf{X} = \frac{\partial \boldsymbol{\eta}}{\partial \beta_1}$ reduz-se a um vetor coluna unitário ($N \times 1$), de modo que $\mathbf{X}^T\mathbf{X} = N$. O estimador de Mínimos Quadrados Ordin\'{a}rios (OLS) fornece a média amostral $\hat{\beta}_{1,\text{OLS}}$ e a vari\^{a}ncia não-viesada do ruído $s^2 = \frac{S_{\text{OLS}}}{N-1}$. Para verificar o efeito de eventuais variações locais de variância e picos de correlação PIV, aplica-se também o estimador de Mínimos Quadrados Ponderados (WLS / Gauss-Markov) $\hat{\beta}_{1,\text{WLS}} = (\mathbf{X}^T\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^T\mathbf{W}\mathbf{Y}$, com pesos $W_{ii} = 1/\hat{\sigma}_{\text{local},i}^2$ calculados em janelas de $30$ quadros ($0{,}25\text{ s}$).

\begin{table}[H]
\centering
\begin{tabular}{l c}
\hline
\textbf{Indicador Estatístico} & \textbf{Valor Estimado} \\ \hline
)TEX";

    tex << std::fixed << std::setprecision(6)
        << "N\\'{u}mero de amostras ($N = \\mathbf{X}^T\\mathbf{X}$) & " << ruidoPIV.N << " \\\\\n"
        << "Estimativa OLS ($\\hat{\\beta}_{1,\\text{OLS}}$) (px/frame) & " << ruidoPIV.beta1_ols << " \\\\\n"
        << "Vari\\^{a}ncia da estimativa OLS ($V(\\hat{\\beta}_{1,\\text{OLS}})$) & " << std::scientific << ruidoPIV.var_beta1_ols << " \\\\\n"
        << std::fixed
        << "Estimativa WLS / Gauss-Markov ($\\hat{\\beta}_{1,\\text{WLS}}$) (px/frame) & " << ruidoPIV.beta1_wls << " \\\\\n"
        << "Vari\\^{a}ncia da estimativa WLS ($V(\\hat{\\beta}_{1,\\text{WLS}})$) & " << std::scientific << ruidoPIV.var_beta1_wls << " \\\\\n"
        << std::fixed
        << "Soma dos quadrados dos res\\'{i}duos ($S_{\\text{OLS}}$) & " << ruidoPIV.S_ols << " \\\\\n"
        << "Vari\\^{a}ncia do ru\\'{i}do ($s^2 = S_{\\text{OLS}}/(N-1)$) & " << ruidoPIV.s2_ruido << " \\\\\n"
        << "Magnitude do ru\\'{i}do ($\\hat{\\sigma}_\\varepsilon = \\sqrt{s^2}$) (px/frame) & " << ruidoPIV.sigma_ruido << " \\\\\n"
        << "Amplitude m\\'{i}nima / m\\'{a}xima dos res\\'{i}duos ($e_i$) & " << ruidoPIV.min_res << " / " << ruidoPIV.max_res << " \\\\\n";

    tex << R"TEX(\hline
\end{tabular}
\caption{Indicadores numéricos da caracterização do ruído experimental no ponto $(L=0, C=0)$.}
\label{tab:ruido_piv}
\end{table}

\subsection[Diagnóstico dos Resíduos (ei = Yi - beta OLS)]
{Diagnóstico dos Resíduos ($e_i = Y_i - \beta_{OLS}$)}

% --- GRAFICO 1: SERIE TEMPORAL DOS RESIDUOS ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Tempo $t$ [s]},
    ylabel={Resíduo $e_i$ [px/frame]},
    title={Série Temporal dos Resíduos (Ruído Isolado)},
    grid=major,
    xmin=0, xmax=15
]
\addplot[only marks, mark=*, mark size=0.7pt, blue!70!black] coordinates {
)TEX";

    for (size_t i = 0; i < piv.tempo.size(); ++i) {
        tex << "(" << std::fixed << std::setprecision(4) << piv.tempo[i] << ","
            << std::setprecision(5) << ruidoPIV.residuals[i] << ") ";
    }

    tex << R"TEX(};
\addplot[red, dashed, thick, domain=0:15] {0};
\end{axis}
\end{tikzpicture}
\caption{Evolução temporal dos resíduos $e_i$ ao longo dos $15\text{ s}$ de aquisição.}
\end{figure}

% --- GRAFICO 2: FUNCAO DE AUTOCORRELACAO ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Atraso (\textit{Lag}) $k$ [quadros]},
    ylabel={Autocorrelação $r_k$},
    title={Correlograma dos Resíduos e Teste de Ruído Branco},
    grid=major,
    xmin=1, xmax=30,
    ymin=-0.3, ymax=1.0
]
\addplot[ycomb, mark=*, thick, teal] coordinates {
)TEX";

    for (size_t k = 0; k < ruidoPIV.autocorrelacao.size(); ++k) {
        tex << "(" << (k + 1) << "," << std::fixed << std::setprecision(5) << ruidoPIV.autocorrelacao[k] << ") ";
    }

    double ic_95 = 1.96 / std::sqrt(static_cast<double>(ruidoPIV.N));
    tex << R"TEX(};
\addplot[red, dashed, domain=1:30] {)TEX" << ic_95 << R"TEX(};
\addplot[red, dashed, domain=1:30] {-)TEX" << ic_95 << R"TEX(};
\addplot[black, domain=1:30] {0};
\end{axis}
\end{tikzpicture}
\caption{Função de autocorrelação $r_k$ com limites de $95\%$ ($\pm 1{,}96/\sqrt{N}$) para ruído não correlacionado.}
\end{figure}

% --- GRAFICO 3: HISTOGRAMA DOS RESIDUOS ---
\begin{figure}[H]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Classe de Resíduo $e_i$ [px/frame]},
    ylabel={Frequ\^{e}ncia Absoluta},
    title={Distribuição dos Resíduos (Diagnóstico de Normalidade)},
    ybar,
    bar width=8pt,
    grid=major,
    ymin=0
]
\addplot[fill=blue!45, draw=blue!80!black] coordinates {
)TEX";

    for (const auto& bin : ruidoPIV.histograma) {
        tex << "(" << std::fixed << std::setprecision(4) << bin.centro << "," << bin.contagem << ") ";
    }

    tex << R"TEX(};
\end{axis}
\end{tikzpicture}
\caption{Histograma dos resíduos $e_i$ para avaliação de simetria e presen\c{c}a de \textit{outliers}.}
\end{figure}
)TEX";

    tex << R"TEX(
\subsection{Estratifica\c{c}\~{a}o Temporal Fixa (Janelas de 12 Quadros / 0,10~s)}

Como a velocidade transversal $V(t)$ sofre oscila\c{c}\~{o}es f\'{\i}sicas lentas ao longo dos $15\text{ s}$ de aquisi\c{c}\~{a}o, o modelo global estacion\'{a}rio ($Y_i = \beta_1 + \varepsilon_i$) incorpora parte dessa din\^{a}mica f\'{\i}sica nos res\'{\i}duos (\textit{inadequa\c{c}\~{a}o do modelo} segundo \cite{Beck1977}), inflando a vari\^{a}ncia estimada e gerando autocorrela\c{c}\~{a}o persistente at\'{e} o atraso $k \approx 14$. Para isolar o ru\'{\i}do instrumental de alta frequ\^{e}ncia sem introduzir vi\'{e}s de sele\c{c}\~{a}o, particionou-se a s\'{e}rie em $K = 149$ estratos consecutivos de $12$ quadros ($0{,}10\text{ s}$), regime no qual o escoamento \'{e} localmente quase estacion\'{a}rio ($Y_{k,j} = \mu_k + \varepsilon_{k,j}$), calculando-se a vari\^{a}ncia agrupada (\textit{pooled variance}):
\[
s_{\text{pooled}}^2 = \frac{\sum_{k=1}^{K} \sum_{j=1}^{12} (Y_{k,j} - \bar{Y}_k)^2}{N_{\text{est}} - K}, \qquad \hat{\sigma}_{\text{estrato}} = \sqrt{s_{\text{pooled}}^2}
\]

\begin{table}[htbp]
\centering
\resizebox{\textwidth}{!}{%
\begin{tabular}{l c c}
\hline
\textbf{M\'{e}trica de Caracteriza\c{c}\~{a}o do Ru\'{\i}do} & \textbf{Modelo Global (15~s)} & \textbf{Estratificado (12 quadros / 0,10~s)} \\ \hline
)TEX";

    tex << "N\\'{u}mero de amostras / graus de liberdade & $" << ruidoPIV.N << "$ / $" << (ruidoPIV.N - 1) << "$ & $"
        << ruidoPIV.N_estratificado << "$ / $" << (ruidoPIV.N_estratificado - ruidoPIV.num_estratos) << "$ \\\\\n"
        << "Soma dos quadrados dos res\\'{i}duos ($S$) & " << std::fixed << std::setprecision(4) << ruidoPIV.S_ols << " & " << ruidoPIV.S_pooled << " \\\\\n"
        << "Vari\\^{a}ncia do ru\\'{i}do ($s^2$ vs. $s_{\\text{pooled}}^2$) & " << ruidoPIV.s2_ruido << " & " << ruidoPIV.s2_pooled << " \\\\\n"
        << "Magnitude do ru\\'{i}do ($\\hat{\\sigma}_\\varepsilon$) [px/frame] & " << ruidoPIV.sigma_ruido << " & " << ruidoPIV.sigma_estrato << " \\\\\n"
        << "Autocorrela\\c{c}\\~{a}o de 1\\textordfeminine{} ordem ($r_1$) & " << ruidoPIV.autocorrelacao[0] << " & " << ruidoPIV.r1_estrato << " \\\\\n"
        << "Parcela da vari\\^{a}ncia devida \\`{a} deriva f\\'{i}sica lenta & --- & $" << std::setprecision(1) << ruidoPIV.reducao_variancia_pct << "\\%$ \\\\\n";

    tex << R"TEX(\hline
\end{tabular}}
\caption{Compara\c{c}\~{a}o entre a an\'{a}lise global e a estratifica\c{c}\~{a}o temporal fixa de 12 quadros.}
\label{tab:estratificacao_piv}
\end{table}

\begin{figure}[htbp]
\centering
\begin{tikzpicture}
\begin{axis}[
    width=14cm, height=5.5cm,
    xlabel={Atraso (\textit{Lag}) $k$ [quadros]},
    ylabel={Autocorrela\c{c}\~{a}o $r_k$},
    title={Compara\c{c}\~{a}o do Correlograma: Global vs. Estratificado (12 Quadros)},
    grid=major, xmin=1, xmax=30, ylim=-0.35, ymax=0.5,
    legend pos=north east
]
\addplot[thick, blue, mark=*, mark size=1.5pt] coordinates {
)TEX";
    for (size_t k = 0; k < ruidoPIV.autocorrelacao.size(); ++k)
        tex << "(" << (k + 1) << "," << std::fixed << std::setprecision(5) << ruidoPIV.autocorrelacao[k] << ") ";
    tex << "};\n\\addlegendentry{Modelo Global (15~s)}\n\\addplot[thick, red, mark=square*, mark size=1.5pt] coordinates {\n";
    for (size_t k = 0; k < ruidoPIV.autocorrelacao_estrato.size(); ++k)
        tex << "(" << (k + 1) << "," << std::fixed << std::setprecision(5) << ruidoPIV.autocorrelacao_estrato[k] << ") ";
    double ic_est = 1.96 / std::sqrt(static_cast<double>(ruidoPIV.N_estratificado));
    tex << "};\n\\addlegendentry{Estratificado (12 quadros)}\n"
        << "\\addplot[black, dashed, domain=1:30] {" << ic_est << "};\n"
        << "\\addlegendentry{Limite 95\\% ($\\pm 1{,}96/\\sqrt{N}$)}\n"
        << "\\addplot[black, dashed, domain=1:30] {-" << ic_est << "};\n"
        << "\\end{axis}\n\\end{tikzpicture}\n"
        << "\\caption{Efeito da estratifica\c{c}\~{a}o de 12 quadros na remo\c{c}\~{a}o da autocorrela\c{c}\~{a}o de baixa frequ\^{e}ncia.}\n"
        << "\\label{fig:correlograma_estratificado}\n\\end{figure}\n";

    // ... [MANTER O BLOCO DO APENDICE E COMPILACAO DO PDFLATEX NO FINAL] ...

    // Opcional: Só imprime o código C++ no PDF se você passar 'true' no Main.cpp
    if (incluirCodigoNoApendice) {
        tex << "\\appendix\n\\section{Apêndice - Código C++}\n"
            << "\\lstinputlisting[language=C++, basicstyle=\\ttfamily\\footnotesize, breaklines=true]{IPE.cpp}\n";
    }

    tex << "{\\raggedright\n\\bibliographystyle{plain}\n\\bibliography{referencias}\n}\n"
    << "\\includepdf[pages=-, fitpaper=true, addtotoc={1,chapter,1,Ap\\^{e}ndice A -- Apresenta\\c{c}\\~{a}o do Trabalho Final (PIV),app:slides}]{Apresentacao_PIV.pdf}\n"
    << "\\includepdf[pages=-, fitpaper=true, addtotoc={1,chapter,1,Anexo A -- Artigo Base (Rodr\\'{i}guez-Asensio et al.\\, 2026),anx:artigo}]{artigo_rodriguez_2026.pdf}\n"
    << "\\end{document}\n";
    tex.close();

    // Compila LaTeX + BibTeX + LaTeX (para resolver referências e citações) e limpa temporários
    std::string cmd = "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + filename + ".tex ; "
                      "/Library/TeX/texbin/bibtex " + filename + " ; "
                      "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + filename + ".tex ; "
                      "/Library/TeX/texbin/pdflatex -interaction=nonstopmode " + filename + ".tex";
    system(cmd.c_str());
}