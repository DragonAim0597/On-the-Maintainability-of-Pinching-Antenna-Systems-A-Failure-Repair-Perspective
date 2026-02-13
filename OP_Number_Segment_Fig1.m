%% Probability of Non-Zero Rate
h = 3; % height
f = 28*1e9; % carrier frequency
c = 299792458; % speed of light
lambda = c/f; % wavelength
k0 = 2*pi/lambda; % wavenumber
neff = 1.4; % effective refractive index
eta = (lambda/(4*pi))^2;
power = 10;
noise = 10^(-90/10); % noise power
Dx = 50; % side Length
v0 = 0.3; % failure-repair rate ratio
Segment_Number = [1:2:51];
Monte_Carlo = 1e6;
PASS = zeros(1,length(Segment_Number));
SWAN_SS = zeros(1,length(Segment_Number));
SWAN_SA1 = zeros(1,length(Segment_Number));
SWAN_SA2 = zeros(1,length(Segment_Number));
SWAN_SA3 = zeros(1,length(Segment_Number));
for index = [1:1:length(Segment_Number)]
    M = Segment_Number(index);
    L = Dx / M;
    PASS(index) = 1 - 1/(v0 * Dx^2 + 1);
    SWAN_SS(index) = 1 - 1/(v0 * L^2 + 1);
    P1 = 1/(v0 * L^2 + 1);
    B = double(rand(Monte_Carlo,M) < P1);  
    uy = 0;
    ux = Dx / 2;
    cy = h^2 + uy^2;
    target =  log2(1 + (sqrt(eta) / sqrt(cy))^2 * power / noise) * 0.9;
    %% SWAN - SA
    if ux / L == M
        M0 = M;
    elseif mod(ux, L) == 0
        M0 = ux / L + 1;
    else
        M0 = ceil(ux / L);
    end
    d_previous = ux;
    M_right = [(M0 + 1):1:M];
    distance_right = ones(1, length(M_right));
    for m_index = [1:1:length(M_right)]
        m = M_right(m_index);
        psi0 = (m - 1) * L;
        psi1 = max([d_previous + lambda / 2, psi0]);
        d0 = sqrt((psi1 - ux)^2 + cy) + neff * (psi1 - psi0);
        d = d0 + mod(sqrt(cy) + neff * (ux - ((M0 - 1) * L)) - d0, lambda);
        Delta = (ux - psi0)^2 * (neff^2) - 2 * d * neff * (ux - psi0) + cy * (neff^2 - 1) + d^2;
        v = ((neff^2) * psi0 + d * neff - sqrt(Delta) - ux)/(neff^2 - 1) - psi1;
        d_previous = psi1 + v;
        distance_right(m_index) = d_previous;
    end
    d_previous = ux;
    M_left = [(M0 - 1):(-1):1];
    distance_left = ones(1, length(M_left));
    for m_index = [1:1:length(M_left)]
        m = M_left(m_index);
        psi0 = (m - 1) * L;
        psi1 = min([d_previous - lambda / 2, psi0 + L]);
        d0 = sqrt((psi1 - ux)^2 + cy) + neff * (psi1 - psi0);
        d = d0 - mod(d0 - (sqrt(cy) + neff * (ux - ((M0 - 1) * L))), lambda);
        Delta = (ux - psi0)^2 * (neff^2) - 2 * d * neff * (ux - psi0) + cy * (neff^2 - 1) + d^2;
        v = psi1 - ((neff^2) * psi0 + d * neff - sqrt(Delta) - ux)/(neff^2 - 1);
        d_previous = psi1 - v;
        distance_left(m_index) = d_previous;
    end
    distance = [flip(distance_left), ux, distance_right];
    Gain = transpose(1./sqrt(cy + (distance - ux).^2));
    Number = sum(B, 2);
    Number(find(Number == 0)) = Inf;
    SWAN_SA1(index) = length(find(log2(1 + power * eta / noise * ((B * Gain).^2) ./ Number) < target)) / Monte_Carlo;
    mu1 = P1 * (1 / sqrt(cy) + 2 / L * asinh(L * (M - 1) / (2* sqrt(cy))));
%     mu1 = P1 * sum(1./sqrt(cy + (distance - ux).^2));
    sigma1 = P1 * (1 - P1) / sqrt(cy) * (1 / sqrt(cy) + 2 / L * atan(L * (M - 1) / (2* sqrt(cy))));
%     sigma1 = P1 * (1 - P1) * sum(1./(cy + (distance - ux).^2));
    SWAN_SA2(index) = normcdf((sqrt((2^target - 1) * M * noise / power / eta) - mu1) / sqrt(sigma1));
    distance = [flip(ux - L * ([1:1:((M - 1)/2)])), ux, ux + L * ([1:1:((M - 1)/2)])];
    Gain = transpose(1./sqrt(cy + (distance - ux).^2) .* exp(-1*sqrt(-1)*2*pi/lambda*(sqrt(cy + (distance - ux).^2) + neff * distance)));
    Number = sum(B, 2);
    Number(find(Number == 0)) = Inf;
    SWAN_SA3(index) = length(find(log2(1 + power * eta / noise * ((abs(B * Gain)).^2) ./ Number) < target)) / Monte_Carlo;
end
MarkerSize_n = 14;
LineWidth_n = 3;
plot(Segment_Number,PASS,'-o','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Segment_Number,SWAN_SS,'-s','MarkerSize',MarkerSize_n,'Color',[53,144,58]/255,'LineWidth',LineWidth_n);
hold on;
plot(Segment_Number,SWAN_SA1,'-','MarkerSize',MarkerSize_n,'Color',[190,42,44]/255,'LineWidth',LineWidth_n);
hold on;
plot(Segment_Number,SWAN_SA2,'--','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
hold on;
plot(Segment_Number,SWAN_SA3,':','MarkerSize',MarkerSize_n,'Color',[32,110,158]/255,'LineWidth',LineWidth_n);
hold on;
% ylim([1e-2,1]);
xlim([1,51]);
Data = [PASS;SWAN_SS;SWAN_SA1;SWAN_SA2;SWAN_SA3];
save OP_Number_Segment_Fig1 Data
% xlim([1,401]);
% Data = [Data;PASS1;PASS2;PASS3;PASS4;PASS5];
% ylabel('Uplink Received SNR','Fontsize',25, 'Fontname', 'Times New Roman');
% xlabel('Number of Segments','Fontsize',25,'Fontname', 'Times New Roman');
% h = legend('Conventional PASS','SWAN');
% set(h,'location','northeast','Fontsize',22,'Fontname', 'Times New Roman','ItemTokenSize',[81,54],'box','off');
% set(gca,'FontSize',25, 'Fontname', 'Times New Roman');
% set(gca,'XMinorTick','on');
% set(gca,'YMinorTick','on');
% set(gca,'LineWidth',1.5);
% fig = gcf;
% fig.PaperUnits = 'inches';
% fig.PaperPosition = [0 0 12 6];
% print('Uplink_Received_SNR_SA_Number_Segment.eps','-depsc','-r600');