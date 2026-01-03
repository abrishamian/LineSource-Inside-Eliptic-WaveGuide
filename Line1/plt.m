close all
clear all
load cx.p
load cy.p
 plot(cx(:,1),cx(:,2)/max(cx(:,2)),'b','Linewidth',2.);
 hold;
 plot(cy(:,1),cy(:,2)/max(cy(:,2)),'r','Linewidth',2.);
load sx.p
load sy.p
plot(sx(:,1),sx(:,2)/max(sx(:,2)),'b O','Linewidth',2.5);
plot(sy(:,1),sy(:,2)/max(sy(:,2)),'r*','Linewidth',2.5);
grid;
legend('Series : x','Series : y','FDTD : x ','FDTD : y',2)
title('Electric Field along X & Y axis by Line Source inside Hollow Conducting Elliptic Cylinder')
xlabel('Distance [cm]')
ylabel('Normalized Electric Field')
axis tight
gtext('A=\lambda/2,B=\lambda/4,  Antenna Location (A/2,B/2)')
pause(8)
print -djpeg -r250 ELcXY.jpg
close all