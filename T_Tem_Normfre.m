clear all;
clc;
jxconstants;
c_const=c0*10^6;                        % 光速，单位um
eta0=sqrt(eps0/mu0);                    % 介质的光导纳,这里一定要自己定义，程序包里的那个刚好是这个的倒数，那样是不对的,那里是阻抗
%% 归一化频率参考点，T=100，P=0，λ=1.55μm
lambda0=1.55;
f0=c_const/lambda0;
omega0=2*pi*f0;
q=0;
ns0=0.9994+1i*0.01*q;                               % 高折射率介质的折射率（放在缺陷晶体的左边）
nd0=3.5678-1i*0.01*q;                               % 低折射率介质的折射率（放在缺陷晶体的左边）
omega_gap=omega0*4*asin(abs((nd0-ns0)/(nd0+ns0)))/pi;        % 能隙宽度

%% 
n0=1;                                      % 真空中折射率                          
ni=1.0;                                    % 入射环境
no=1.0;                                    % 出射环境
degree=0;
theta=degree*pi/180;                               % 把入射角换成弧度
lam_0=6.1;                              % Tem=0时，penitration depth
P=0; 
ns=1;
s0=lambda0/real(ns)/4;                                      % Semiconductor 厚度10nm
ss=s0;
d0=lambda0/real(nd0)/4;                                      % 介质厚度40nm
dd=d0*(1-(0.016-0.0074)*P);
Tc=134;
 
TemN=201;% 扫描温度变化的点
Tem=linspace(0,200,TemN);                    % 扫描温度变化的点

OmgN=6001;
omega=omega0+linspace(-1,1,OmgN)*omega_gap;
lambda=2*pi*c_const./omega;
lam_L=lam_0./(1-(Tem/Tc)).^(1/3);

%%
for jj=1:TemN
    
    jj;
    
    C_theta0=sqrt(1-(n0*sin(theta)/ni)^2);              % n0是空气折射率,ni是入射方环境的折射率，因为激光是从真空打入，故考虑n0 
    etai=eta0*ni/C_theta0;                              % 入射方光学导纳
    C_thetao=sqrt(1-(n0*sin(theta)/no)^2);              % 出射方环境的出射角度的余弦
    etao=eta0*no/C_thetao;                              % 出射方光学导纳     
       
for ii=1:OmgN
    
    ii;
    eps_d(jj)=12.74*10^(-0.00173*P)*10^(0.000094*(Tem(jj)-75.6));
    nd=sqrt(eps_d);

    C_thetas=sqrt(1-(n0*sin(theta)/ns)^2);              %出射方环境的出射角度
    etaa=ns*eta0/C_thetas;                              %介质导纳
    C_thetad=sqrt(1-(n0*sin(theta)/nd(jj))^2);              %出射方环境的出射角度
    etab=nd(jj)*eta0/C_thetad;                              %介质导纳 
       
    bs(jj,ii)=2*pi*ns*ss*C_thetas/lambda(ii);
    bd(jj,ii)=2*pi*nd(jj)*dd*C_thetad/lambda(ii);
    
    d1=cos(bs(jj,ii));d2=sin(bs(jj,ii));
    d3=cos(bd(jj,ii));d4=sin(bd(jj,ii));
    
    xs=[d1,-1i*d2/etaa;-1i*etaa*d2,d1];    % Superconductor	A
    xd=[d3,-1i*d4/etab;-1i*etab*d4,d3];    % GaAs           D
%%
    x1=(xs*xd)^3;
    x2=(xd*xs)^3;
    zb=x1*x2;     
 
    
    r_1=zb(1,1)*etai+zb(1,2)*etai*etao-zb(2,1)-zb(2,2)*etao;
    r_2=zb(1,1)*etai+zb(1,2)*etai*etao+zb(2,1)+zb(2,2)*etao;
    rb=r_1/r_2;
    phirb(ii)=angle(rb);
    Rb(ii)=abs(rb)^2;
  
    t_1=2*etai;
    t_2=zb(1,1)*etai+zb(1,2)*etai*etao+zb(2,1)+zb(2,2)*etao;
    tb=t_1*C_theta0/t_2/C_thetao;
    phitb(ii)=angle(tb);
    Tb(ii)=abs(tb)^2;
   
%% 从左向右入射  forward  
    x3=(xs*xd)^3;
    x4=(xd*xs)^3;
    zf=x3*x4;     
    
    r_3=zf(1,1)*etai+zf(1,2)*etai*etao-zf(2,1)-zf(2,2)*etao;
    r_4=zf(1,1)*etai+zf(1,2)*etai*etao+zf(2,1)+zf(2,2)*etao;
    rf=r_3/r_4;
    phirf(ii)=angle(rf);
    Rf(ii)=abs(rf)^2;
  
    t_3=2*etai;
    t_4=zf(1,1)*etai+zf(1,2)*etai*etao+zf(2,1)+zf(2,2)*etao;
    tf=t_3*C_theta0/t_4/C_thetao;
    phitf(ii)=angle(tf);
    Tf(ii)=abs(tf)^2;
    
end

RRb(jj,:)=Rb;
TTb(jj,:)=Tb;
pphirb(jj,:)=phirb;
pphitb(jj,:)=phitb;

TTf(jj,:)=Tf;
RRf(jj,:)=Rf;
pphirf(jj,:)=phirf;
pphitf(jj,:)=phitf;

end

%% TTf
jxfigure(0.6,0.5);
h0=jxplot((omega-omega0)./omega_gap,TTf(1,:),'r--','LineWidth',1.5);
hold on
h1=jxplot((omega-omega0)./omega_gap,TTf(51,:),'b:','LineWidth',1.5);
hold on
h2=jxplot((omega-omega0)./omega_gap,TTf(101,:),'g-.','LineWidth',1.5);
hold on
h3=jxplot((omega-omega0)./omega_gap,TTf(151,:),'k','LineWidth',1.5);
hold on
hleg1=jxlegend([h0,h1,h2,h3],{'Te=0K','Te=50K','Te=100K','Te=150K'},3)
jxlabel('(\omega-\omega_0)/\omega_g_a_p','T_f');                  
xlim([-0.04,0.04]);       
set(gca,'xtick',[-0.04:0.02:0.04]);

%% TTf
jxfigure(1.38,0.4);
h0=jxplot((omega-omega0)./omega_gap,TTf(1,:),'r--','LineWidth',1.5);
hold on
h1=jxplot((omega-omega0)./omega_gap,TTf(21,:),'b:','LineWidth',1.5);
hold on
h2=jxplot((omega-omega0)./omega_gap,TTf(41,:),'g-.','LineWidth',1.5);
hold on
h3=jxplot((omega-omega0)./omega_gap,TTf(61,:),'k','LineWidth',1.5);
hold on
h4=jxplot((omega-omega0)./omega_gap,TTf(81,:),'m','LineWidth',1.5);
hold on
h5=jxplot((omega-omega0)./omega_gap,TTf(101,:),'b','LineWidth',1);
hold on
h6=jxplot((omega-omega0)./omega_gap,TTf(121,:),'k','LineWidth',1);
hold on
h7=jxplot((omega-omega0)./omega_gap,TTf(141,:),'r--','LineWidth',1.5);
hold on
h8=jxplot((omega-omega0)./omega_gap,TTf(161,:),'b:','LineWidth',1.5);
hold on
h9=jxplot((omega-omega0)./omega_gap,TTf(181,:),'r--','LineWidth',1.5);
hold on
h10=jxplot((omega-omega0)./omega_gap,TTf(201,:),'b:','LineWidth',1.5);
hold on
jxlabel('(\omega-\omega_0)/\omega_g_a_p','T');                  
xlim([-0.04,0.04]);       
set(gca,'xtick',[-0.04:0.04:0.04]);

%%
x0=[0.008,0.005667,0.00333,0.001333,-0.001,-0.003,-0.005667,-0.007667,-0.01,-0.01233,-0.01467]; 
x2=2*pi*c_const./(x0*omega_gap+omega0);
%% 3D  Re(n_s)_Tem_Frequency
jxfigure(0.6,0.5);
surf((omega-omega0)./omega_gap,Tem,real(ns));
xlim([-1,1]);       
set(gca,'xtick',[-1:1:1]);
ylim([0,200]);       
set(gca,'ytick',[0:100:200]);

alpha(0.6)
shading flat
view([-12,6]);
jxcolormap('jet',256)

%% Re(n_s)_Tem
jxfigure(0.6,0.5);
h0=jxplot(Tem,real(ns(:,3001)),'b','LineWidth',1.5);
hold on
jxlabel('Temperature','Re(n_s)');             
xlim([0,200]);       
set(gca,'xtick',[0:50:200]);

%% Im(n_s)_Tem
jxfigure(0.6,0.5);
h0=jxplot(Tem,imag(ns(:,3001)),'--r','LineWidth',1.5);
hold on
jxlabel('Temperature','Im(n_s)');             
xlim([0,200]);       
set(gca,'xtick',[0:50:200]);

%% n_d_Tem
jxfigure(0.6,0.5);
h0=jxplot(Tem,nd,'--r','LineWidth',1.5);
hold on
jxlabel('Temperature','n_d');             
xlim([0,200]);       
set(gca,'xtick',[0:50:200]);
ylim([3.5,3.65]);                        
set(gca,'ytick',[3.5:0.05:3.65]);
%% TTf s=10 nm
jxfigure(1.38,0.4);
h0=jxplot(Fre,TTf(21,:),'b','LineWidth',1.5);
hold on
hleg1=jxlegend([h0],{'d=44 nm, S_{10}'},3);
jxlabel('f(Hz)','T_f');             
xlim([6*10^14,25*10^14]);       
set(gca,'xtick',[6*10^14:2.5*10^14:25*10^14]);
ylim([-0.1,1.1]);                        
set(gca,'ytick',[0:0.2:1]); 
%% TTb
jxfigure(0.6,0.5);
h0=jxplot((omega-omega0)./omega_gap,TTb(1,:),'r--','LineWidth',1.5);
hold on
h1=jxplot((omega-omega0)./omega_gap,TTb(51,:),'b:','LineWidth',1.5);
hold on
h2=jxplot((omega-omega0)./omega_gap,TTb(101,:),'g-.','LineWidth',1.5);
hold on
h3=jxplot((omega-omega0)./omega_gap,TTb(151,:),'k','LineWidth',1.5);
hold on
h4=jxplot((omega-omega0)./omega_gap,TTb(201,:),'c','LineWidth',1.5);
hold on
hleg1=jxlegend([h0,h1,h2,h3,h4],{'Te=0K','Te=50K','Te=100K','Te=150K','Te=200K'},3)
jxlabel('(\omega-\omega_0)/\omega_g_a_p','T');                  
xlim([-0.04,0.04]);       
set(gca,'xtick',[-0.04:0.02:0.04]);
ylim([-0.1,1.4]);                        
set(gca,'ytick',[0:0.5:1]); 

%% 3D logTTf
jxfigure(0.6,0.5);
surf((omega-omega0)./omega_gap,Tem,TTf);

xlim([-1,1]);       
set(gca,'xtick',[-1:1:1]);
ylim([0,200]);       
set(gca,'ytick',[0:100:200]);
alpha(0.6)
shading flat
view([-12,6]);
jxcolormap('jet',256)

%% 2D logTTf
jxfigure(0.6,0.5)
jximage((omega-omega0)./omega_gap,Tem,log10(TTf));
xlim([-1,1]);       
set(gca,'xtick',[-1:0.5:1]);
ylim([0,200]);       
set(gca,'ytick',[0:100:200]);

