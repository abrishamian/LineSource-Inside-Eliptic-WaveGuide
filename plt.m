close all
clear all
load cx.p
load sx.p
load mx.p

 plot(cx(:,1),cx(:,2)/max(cx(:,2)),'b','Linewidth',2.5);
 hold;
 plot(sx(:,1),sx(:,2)/max(sx(:,2)),'r*','Linewidth',.5);
 plot(mx(:,1),mx(:,2)/max(mx(:,2)),'k v','Linewidth',1);

title('Electric Field along X axis by Line Source inside Hollow Conducting Elliptic Cylinder')
xlabel('Distance [cm]')
ylabel('Normalized Electric Field')
 legend('Series','FDTD','MoM',0)
grid;
axis tight
gtext('A=\lambda/2,B=\lambda/4,  Antenna Location (A/2,B/2)')
pause(4)
print -djpeg -r250 ELcX.jpg
close all
 
load cy.p
load sy.p
load my.p
plot(cy(:,1),cy(:,2)/max(cy(:,2)),'b','Linewidth',2.5);
hold;
plot(sy(:,1),sy(:,2)/max(sy(:,2)),'r*','Linewidth',.5);
plot(my(:,1),my(:,2)/max(my(:,2)),'k v','Linewidth',1);

title('Electric Field along Y axis by Line Source inside Hollow Conducting Elliptic Cylinder')
xlabel('Distance [cm]')
ylabel('Normalized Electric Field')
 legend('Series','FDTD','MoM',0)
grid;
axis tight
gtext('A=\lambda/2,B=\lambda/4,  Antenna Location (A/2,B/2)')
pause(4)
print -djpeg -r250 ELcY.jpg
close all