      subroutine header

      write(6,100) 
      write(6,110)
      write(6,120)
      write(6,130)
      write(6,140)
      write(6,150)
      write(6,130)
      write(6,160)
      write(6,170)
      write(6,180)
      write(6,190)
      write(6,100) 

 100  format(1X,70(1H*))
 110  format(1X,2(1H*),31X,'ANT',32X,2(1H*))
 120  format(1X,2(1H*),14X,'Adiabatic and Nonadiabatic Trajectories', &
             13X,2(1H*) )
 130  format(1X,2(1H*),66X,2(1H*) )
 140  format(1X,2(1H*),26X,'Version 2025',28X,2(1H*) )
 150  format(1X,2(1H*),26X,'Jan. 17, 2025',28X,2(1H*) )
 160  format(1X,2(1H*),6X,'Y. Shu, L. Zhang, J. Zheng, R. Meana-Paneda, Z. H. Li, ',5X,2(1H*))
 170  format(1X,2(1H*),12X,'A. W. Jasper, D. A. Bonhommeau, R. Valero, ', 11X,2(1H*))
 180  format(1X,2(1H*),13X,'S. L. Mielke, Z. Varga, and D. G. Truhlar',12X,2(1H*))
 190  format(1X,2(1H*),22X,'University of Minnesota',21X,2(1H*))

      end subroutine header
