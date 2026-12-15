function simulasi_venturi()
% SIMULASI_VENTURI  Analisis tekanan fluida pada pipa Venturi (MATLAB / Octave)
%
% Cara pakai : buka folder matlab/ lalu ketik   simulasi_venturi
% Keluaran   : folder hasil_matlab/ berisi file .csv (tanpa header) dan grafik .png
%              File .csv dipakai oleh skrip validasi GNUplot (../validasi/).
%
% Parameter dan rumus sama dengan makalah dan simulasi.py.

here   = fileparts(mfilename('fullpath'));
outdir = fullfile(here, 'hasil_matlab');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% ---------------- Parameter (ubah di sini) ----------------
rho   = 1000;      % massa jenis air (kg/m^3)
mu    = 1.0e-3;    % viskositas dinamik (Pa.s)
D1    = 0.050;     % diameter inlet (m)
D2    = 0.025;     % diameter leher (m)
P1    = 200e3;     % tekanan inlet gauge (Pa)
Patm  = 101325;    % tekanan atmosfer (Pa)
Pv    = 2339;      % tekanan uap air 20 C (Pa)
Cd    = 0.98;      % koefisien debit
g     = 9.81;      % gravitasi (m/s^2)
rhoHg = 13600;     % massa jenis raksa (kg/m^3)

A1   = pi*D1^2/4;
A2   = pi*D2^2/4;
beta = D2/D1;

%% ---------------- 1. Variasi debit ----------------
Qlps = (1.0:0.5:3.0)';
Q    = Qlps*1e-3;
v1   = Q/A1;
v2   = Q/A2;
dP   = 0.5*rho*(v2.^2 - v1.^2);          % Pa, ideal
dPcd = dP/Cd^2;                          % Pa, terukur
P2   = (P1 - dP)/1e3;                    % kPa gauge
hHg  = dP/((rhoHg - rho)*g)*1000;        % mm raksa
Re1  = rho*v1*D1/mu;

tabel = [Qlps v1 v2 dP/1e3 dPcd/1e3 P2 hHg Re1];
dlmwrite(fullfile(outdir, 'venturi_matlab.csv'), tabel, ...
         'delimiter', ',', 'precision', '%.6f');

fprintf('=== PIPA VENTURI (MATLAB/Octave) ===\n');
fprintf('%6s %7s %7s %8s %8s %8s %8s %8s\n', ...
        'Q', 'v1', 'v2', 'dP', 'dP/Cd2', 'P2', 'hHg', 'Re1');
for i = 1:numel(Qlps)
    fprintf('%6.1f %7.3f %7.3f %8.2f %8.2f %8.2f %8.1f %8.0f\n', tabel(i,:));
end

%% ---------------- 2. Kurva rapat untuk fit ----------------
Qk   = (0.1:0.1:4.0)';
dPk  = 0.5*rho*((Qk*1e-3/A2).^2 - (Qk*1e-3/A1).^2)/1e3;   % kPa
dlmwrite(fullfile(outdir, 'venturi_kurva.csv'), [Qk dPk], ...
         'delimiter', ',', 'precision', '%.6f');

%% ---------------- 3. Cek balik debit ----------------
Qback = A2*sqrt(2*dP/(rho*(1 - beta^4)))*1e3;             % L/s
galat = max(abs(Qback - Qlps));
fprintf('\nCek balik debit: galat maks = %.2e L/s\n', galat);

%% ---------------- 4. Pengaruh diameter leher ----------------
D2v = [0.020 0.025 0.030 0.035]';
Qb  = 2.0e-3;
v2b = Qb./(pi*D2v.^2/4);
v1b = Qb/A1;
dPb = 0.5*rho*(v2b.^2 - v1b^2);
tb  = [D2v*1e3 D2v/D1 v2b dPb/1e3 (P1 - dPb)/1e3];
dlmwrite(fullfile(outdir, 'beta_matlab.csv'), tb, ...
         'delimiter', ',', 'precision', '%.6f');
fprintf('\nPengaruh diameter leher (Q = 2,0 L/s):\n');
fprintf('%7s %5s %7s %8s %8s\n', 'D2(mm)', 'beta', 'v2', 'dP', 'P2');
fprintf('%7.0f %5.1f %7.3f %8.2f %8.2f\n', tb');

%% ---------------- 5. Batas kavitasi ----------------
dPmax = P1 + Patm - Pv;
Qkav  = A2*sqrt(2*dPmax/(rho*(1 - beta^4)))*1e3;
fprintf('\nBatas kavitasi: dP = %.1f kPa, Q = %.2f L/s\n', dPmax/1e3, Qkav);
dlmwrite(fullfile(outdir, 'kavitasi_matlab.csv'), [dPmax/1e3 Qkav], ...
         'delimiter', ',', 'precision', '%.6f');

%% ---------------- 6. Profil tekanan sepanjang pipa ----------------
Lk = ((D1 - D2)/2)/tand(10.5);    % konvergen, sudut total 21 derajat
Ld = ((D1 - D2)/2)/tand(3.5);     % divergen, sudut total 7 derajat
xk = cumsum([0 0.050 Lk D2 Ld 0.050]);
dk = [D1 D1 D2 D2 D1 D1];
xs = linspace(0, xk(end), 600)';
ds = interp1(xk, dk, xs);
vs = 2e-3./(pi*ds.^2/4);
ps = (P1 + 0.5*rho*vs(1)^2 - 0.5*rho*vs.^2)/1e3;
dlmwrite(fullfile(outdir, 'profil_matlab.csv'), [xs*1e3 ds*1e3 vs ps], ...
         'delimiter', ',', 'precision', '%.6f');
fprintf('\nPanjang konvergen = %.1f mm, divergen = %.1f mm\n', Lk*1e3, Ld*1e3);

%% ---------------- 7. Grafik (opsional) ----------------
try
    fig = figure('Visible', 'off', 'Position', [100 100 1000 700]);
    subplot(2,2,1);
    plot(Qk, dPk, 'b-', Qlps, dP/1e3, 'ro');
    xlabel('Q (L/s)'); ylabel('\DeltaP (kPa)');
    title('\DeltaP terhadap debit'); grid on;
    subplot(2,2,2);
    plot(Qk, dPk/Cd^2, 'b--', Qk, dPk, 'b-');
    xlabel('Q (L/s)'); ylabel('\DeltaP (kPa)');
    title('Pengaruh C_d'); legend('terukur', 'ideal', 'Location', 'northwest'); grid on;
    subplot(2,2,3);
    plot(xs*1e3, ps, 'b-'); xlabel('x (mm)'); ylabel('P (kPa gauge)');
    title('Profil tekanan, Q = 2 L/s'); grid on;
    subplot(2,2,4);
    plot(xs*1e3, vs, 'r-'); xlabel('x (mm)'); ylabel('v (m/s)');
    title('Profil kecepatan'); grid on;
    print(fig, fullfile(outdir, 'grafik_venturi_matlab.png'), '-dpng', '-r150');
    close(fig);
catch err
    fprintf('Grafik dilewati: %s\n', err.message);
end

fprintf('\nSelesai. Hasil tersimpan di %s\n', outdir);
end
