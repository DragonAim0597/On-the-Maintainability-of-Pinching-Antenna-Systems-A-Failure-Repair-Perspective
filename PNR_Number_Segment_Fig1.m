%% Probability of Non-Zero Rate
h = 3; % height
f = 28*1e9; % carrier frequency
c = 299792458; % speed of light
lambda = c/f; % wavelength
k0 = 2*pi/lambda; % wavenumber
neff = 1.4; % effective refractive index
eta = (lambda/(4*pi))^2;
L = 1;
Side_Length = [1:1:31];
v0 = 0.01; % failure-repair rate ratio
PASS1 = ones(1, length(Side_Length));
PASS2 = ones(1, length(Side_Length));
PASS3 = ones(1, length(Side_Length));
SWAN_SS1 = ones(1, length(Side_Length));
SWAN_SS2 = ones(1, length(Side_Length));
SWAN_SS3 = ones(1, length(Side_Length));
SWAN_SA1 = ones(1, length(Side_Length));
SWAN_SA2 = ones(1, length(Side_Length));
SWAN_SA3 = ones(1, length(Side_Length));
for index = [1:1:length(Side_Length)]
    Dx = Side_Length(index) * L;
    M = Dx / L;
    %% Conventional PASS
    v0 = 0.5;
    PASS1(index) = 1 / (1 + v0 * Dx^2);
    v0 = 0.3;
    PASS2(index) = 1 / (1 + v0 * Dx^2);
    v0 = 0.1;
    PASS3(index) = 1 / (1 + v0 * Dx^2);
    %% SWAN - SS
    v0 = 0.5;
    SWAN_SS1(index) = 1 / (1 + v0 * L^2);
    v0 = 0.3;
    SWAN_SS2(index) = 1 / (1 + v0 * L^2);
    v0 = 0.1;
    SWAN_SS3(index) = 1 / (1 + v0 * L^2);
    %% SWAN - SA
    v0 = 0.5;
    SWAN_SA1(index) = 1 - ((v0 * Dx^2)/(v0 * Dx^2 + M^2))^M;
    v0 = 0.3;
    SWAN_SA2(index) = 1 - ((v0 * Dx^2)/(v0 * Dx^2 + M^2))^M;
    v0 = 0.1;
    SWAN_SA3(index) = 1 - ((v0 * Dx^2)/(v0 * Dx^2 + M^2))^M;
end
MarkerSize_n = 14;
LineWidth_n = 3;
plot(Side_Length,PASS1,'-o','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,PASS2,'-s','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,PASS3,'-d','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SS1,'-','MarkerSize',MarkerSize_n,'Color',[190,42,44]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SS2,'--','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SS3,':','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SA1,'-x','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SA2,'-+','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Side_Length,SWAN_SA3,'-*','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
xlim([1,31]);
Data = [PASS1;PASS2;PASS3;SWAN_SS1;SWAN_SS2;SWAN_SS3;SWAN_SA1;SWAN_SA2;SWAN_SA3];
save PNR_Number_Segment_Fig1 Data