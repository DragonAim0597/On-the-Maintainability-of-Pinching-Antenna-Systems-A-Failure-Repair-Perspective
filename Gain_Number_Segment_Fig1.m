%% Performance Gain of the SWAN over the Conventional PASS
h = 3; % height
f = 28*1e9; % carrier frequency
c = 299792458; % speed of light
lambda = c/f; % wavelength
k0 = 2*pi/lambda; % wavenumber
neff = 1.4; % effective refractive index
eta = (lambda/(4*pi))^2;
L = 1;
Data = [];
for Dx = [20, 50, 100]
    Segment_Number = [1:1:1e3];
    v0 = 0.3; % failure-repair rate ratio
    Asa = ones(1, length(Segment_Number));
    Ass = (v0 * Dx^2 * (Segment_Number.^2) + Segment_Number.^2)./(v0 * Dx^2 + Segment_Number.^2);
    for index = [1:1:length(Segment_Number)]
        M = Segment_Number(index);
        L = Dx / M;
        Asa(index) = (1 + Dx^2 * v0) * (1 - ((L^2 * v0)/(L^2 * v0 + 1))^M);
    end
    Asym = (1 + Dx^2 * v0) * ones(1, length(Segment_Number));
    MarkerSize_n = 14;
    LineWidth_n = 3;
    loglog(Segment_Number,Ass,'-o','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
    hold on;
    loglog(Segment_Number,Asa,'-s','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
    hold on;
    loglog(Segment_Number,Asym,'--','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
    hold on;
    Data = [Data;Ass;Asa;Asym];
end
save Gain_Number_Segment_Fig1 Data
% plot(Side_Length,PASS3,'-d','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SS1,'-','MarkerSize',MarkerSize_n,'Color',[190,42,44]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SS2,'--','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SS3,':','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SA1,'-x','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SA2,'-+','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
% hold on;
% plot(Side_Length,SWAN_SA3,'-*','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
% hold on;
% xlim([1,31]);
% Data = [PASS1;PASS2;PASS3;SWAN_SS1;SWAN_SS2;SWAN_SS3;SWAN_SA1;SWAN_SA2;SWAN_SA3];
% save PNR_Number_Segment_Fig1 Data