clear; clc; close all;

%% 1. Dane nominalne i parametry modelu
TzewN = -20;     % temperatura zewnętrzna [°C]
TkzN  = 30;      % temperatura powietrza nawiewanego [°C]
Tw1N  = 20;      % temperatura w pokoju 1 [°C]
Tw2N  = 15;      % temperatura w pokoju 2 [°C]
PkN   = 10000;   % nominalna moc klimatyzacji [W]
a     = 2;       % stosunek Ks1 / Ks2 oraz A1 / A2

cp   = 1000;     % ciepło właściwe powietrza [J/(kg*K)]
rop  = 1.2;      % gęstość powietrza [kg/m^3]
cpro = cp * rop; % pojemność cieplna strumienia objętościowego [J/(m^3*K)]
Ac   = 50;       % powierzchnia mieszkania [m^2]
h    = 2.5;      % wysokość pomieszczeń [m]

% Pojemności cieplne pomieszczeń
A1  = (a / (a + 1)) * Ac;
A2  = (1 / (a + 1)) * Ac;
Cv1 = cpro * A1 * h;
Cv2 = cpro * A2 * h;

% Parametry statyczne (z równań równowagi w punkcie nominalnym)
fpN = PkN / (cpro * (TkzN - Tw1N));
Ks2 = PkN / (a * (Tw1N - TzewN) + (Tw2N - TzewN));
Ks1 = a * Ks2;
K0  = (PkN - Ks1 * (Tw1N - TzewN)) / (Tw1N - Tw2N);
Kz  = (K0 * Ks2) / (K0 + Ks2);

fprintf('--- WYZNACZONE PARAMETRY MODELU ---\n');
fprintf('fpN = %.4f m^3/s | Ks1 = %.4f W/K | Ks2 = %.4f W/K | K0 = %.4f W/K\n', fpN, Ks1, Ks2, K0);
fprintf('Cv1 = %.1f J/K | Cv2 = %.1f J/K\n\n', Cv1, Cv2);

%% 2. Równania równowagi i weryfikacja punktu nominalnego
Tw1_eq = @(Tkz, Tzew, fp) (cpro * fp .* Tkz + (Ks1 + Kz) * Tzew) ./ (cpro * fp + Ks1 + Kz);
Tw2_eq = @(Tw1, Tzew)     (K0 * Tw1 + Ks2 * Tzew) ./ (K0 + Ks2);

Tw1_stat = Tw1_eq(TkzN, TzewN, fpN);
Tw2_stat = Tw2_eq(Tw1_stat, TzewN);
x0       = [Tw1N; Tw2N];

fprintf('--- WERYFIKACJA PUNKTU PRACY ---\n');
fprintf('Nominalne:  Tw1 = %.4f C, Tw2 = %.4f C\n', Tw1N, Tw2N);
fprintf('Statyczne:  Tw1 = %.4f C, Tw2 = %.4f C\n\n', Tw1_stat, Tw2_stat);

%% 4. Punkty pracy
Tzew = TzewN;
Tkz  = TkzN;
Fp   = fpN;
Tw1  = Tw1_eq(Tkz, Tzew, Fp);
Tw2  = Tw2_eq(Tw1, Tzew);

etykiety = {
    '1) T_{zew}=T_{zewN}, T_{kz}=T_{kzN}, f_p=f_{pN}'
};

fprintf('\n');

%% 5. Parametry zidentyfikowanej transmitancji (metoda stycznej)
t_skok    = 100;    % [s] chwila skoku
czas_stop = 1000;   % [s] czas symulacji

T_A    = 116;
T_B    = 347;
T_0    = T_A - t_skok;
T      = T_B - T_A;
deltax = 15.648 - 15;
deltau = 0.1 * fpN;
k      = deltax / deltau;

%% 6. Symulacja obiektu i transmitancji na jednym schemacie
dTkz  = 0;
dTzew = 0;
dfp   = 0.1 * fpN;

Tkz_0  = Tkz;
Tzew_0 = Tzew;
fp_0   = Fp;
Tw1_0  = Tw1;
Tw2_0  = Tw2;

nazwa_testu = 'Skok f_p o +10% f_{pN} — obiekt vs transmitancja';

out     = sim('schemat', 'StopTime', num2str(czas_stop), 'MaxStep', '1');
t       = out.simout.Time;
Tw1_sim = out.simout.Data(:, 1);
Tw2_sim = out.simout.Data(:, 2);
Tw2_mod = out.simout.Data(:, 3);

if ~exist('./plot', 'dir')
    mkdir('./plot');
end

fig = figure('Name', nazwa_testu);
plot(t, Tw2_sim, 'b', 'LineWidth', 1.5); hold on;
plot(t, Tw2_mod, 'r--', 'LineWidth', 1.5);
grid on;
title(sprintf('%s (w t = %g s)', nazwa_testu, t_skok));
xlabel('Czas [s]');
ylabel('Temperatura T_{w2} [°C]');
legend('Obiekt (Tw2)', 'Transmitancja (metoda stycznej)', 'Location', 'best');

exportgraphics(fig, './plot/wykres_Tw2_porownanie.png', 'Resolution', 300);
