import re
import os

filepath = '/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/ohm_model/zpc.f'
with open(filepath, 'r') as f:
    content = f.read()

# We want to replace qmc_diagnostic_dump
# Let's find where it starts and ends
start_idx = content.find('      subroutine qmc_diagnostic_dump(tcur)')
end_idx = content.find('c=============================================================\n      subroutine get_local_mass_vpot', start_idx)

if start_idx == -1 or end_idx == -1:
    print("Could not find subroutine bounds!")
    exit(1)

new_subroutine = """      subroutine qmc_diagnostic_dump(tcur)
      implicit double precision (a-h,o-z)
      parameter (MAXPTN=400001)
      common /para1/ mul
      common /prec2/gx(MAXPTN),gy(MAXPTN),gz(MAXPTN),ft(MAXPTN),
     &     px(MAXPTN),py(MAXPTN),pz(MAXPTN),e(MAXPTN),
     &     xmass(MAXPTN),ityp(MAXPTN)
      common /para3/ nsevt, nevnt, nsbrun, ievt, isbrun
      common /qmcgrid/ rhob(10,10,10),
     &     mu_c(10,10,10),md_c(10,10,10),ms_c(10,10,10),
     &     vu_c(10,10,10),vd_c(10,10,10),vs_c(10,10,10)
      common /qmcgrad/
     &     dvu_x(10,10,10),dvu_y(10,10,10),dvu_z(10,10,10),
     &     dvd_x(10,10,10),dvd_y(10,10,10),dvd_z(10,10,10),
     &     dvs_x(10,10,10),dvs_y(10,10,10),dvs_z(10,10,10),
     &     dmu_x(10,10,10),dmu_y(10,10,10),dmu_z(10,10,10),
     &     dmd_x(10,10,10),dmd_y(10,10,10),dmd_z(10,10,10),
     &     dms_x(10,10,10),dms_y(10,10,10),dms_z(10,10,10)
      common /qmcbox/ gxmin,gxmax,gymin,gymax,gzmin,gzmax
      common /qmcsmooth/ h_smooth
      
      double precision sum_b, max_rho
      double precision v1_q_mid, v2_q_mid, w_q_mid
      double precision v1_q_fwd, v2_q_fwd, w_q_fwd
      double precision v1_qbar_mid, v2_qbar_mid, w_qbar_mid
      double precision v1_qbar_fwd, v2_qbar_fwd, w_qbar_fwd
      double precision sum_Uv, sum_gradUv, sum_Uv_w
      double precision dx, dy, dz, pt, phi, yrap, epz, empz
      double precision u_val, grad_val
      integer i, ix, iy, iz
      save

      ! 1. Calculate Grid Observables
      dx = (gxmax-gxmin)/10d0
      dy = (gymax-gymin)/10d0
      dz = (gzmax-gzmin)/10d0
      sum_b = 0d0
      max_rho = 0d0
      sum_Uv = 0d0
      sum_gradUv = 0d0
      sum_Uv_w = 0d0

      do iz=1,10
      do iy=1,10
      do ix=1,10
         if (rhob(ix,iy,iz) .gt. max_rho) then
             max_rho = rhob(ix,iy,iz)
         endif
         sum_b = sum_b + rhob(ix,iy,iz) * dx * dy * dz
         
         ! Average vector potential and gradient (weighted by density)
         u_val = (vu_c(ix,iy,iz) + vd_c(ix,iy,iz))/2d0
         grad_val = dsqrt(dvu_x(ix,iy,iz)**2 + dvu_y(ix,iy,iz)**2 
     &                  + dvu_z(ix,iy,iz)**2)
         
         if (rhob(ix,iy,iz) .gt. 1d-5) then
             sum_Uv = sum_Uv + u_val * rhob(ix,iy,iz)
             sum_gradUv = sum_gradUv + grad_val * rhob(ix,iy,iz)
             sum_Uv_w = sum_Uv_w + rhob(ix,iy,iz)
         endif
      enddo
      enddo
      enddo
      
      if (sum_Uv_w .gt. 0d0) then
          sum_Uv = sum_Uv / sum_Uv_w
          sum_gradUv = sum_gradUv / sum_Uv_w
      endif

      ! 2. Calculate Parton Flow
      v1_q_mid = 0d0; v2_q_mid = 0d0; w_q_mid = 0d0
      v1_q_fwd = 0d0; v2_q_fwd = 0d0; w_q_fwd = 0d0
      v1_qbar_mid = 0d0; v2_qbar_mid = 0d0; w_qbar_mid = 0d0
      v1_qbar_fwd = 0d0; v2_qbar_fwd = 0d0; w_qbar_fwd = 0d0

      do i=1,mul
         if (tcur .ge. ft(i)) then
             pt = dsqrt(px(i)**2 + py(i)**2)
             if (pt .gt. 1d-5 .and. e(i) .gt. 1d-5) then
                 epz = e(i) + pz(i)
                 empz = e(i) - pz(i)
                 if (epz .gt. 1d-10 .and. empz .gt. 1d-10) then
                     yrap = 0.5d0 * log(epz / empz)
                     
                     ! Quarks (ityp > 0)
                     if (ityp(i) .gt. 0 .and. ityp(i) .le. 3) then
                         if (abs(yrap) .lt. 0.5d0) then
                             v1_q_mid = v1_q_mid + px(i)/pt
                             v2_q_mid = v2_q_mid + (px(i)**2 - py(i)**2)/pt**2
                             w_q_mid = w_q_mid + 1d0
                         elseif (abs(yrap) .ge. 0.5d0 .and. abs(yrap) .le. 1.0d0) then
                             ! For v1, sign of yrap matters! v1 is an odd function of y
                             if (yrap .gt. 0d0) then
                                 v1_q_fwd = v1_q_fwd + px(i)/pt
                             else
                                 v1_q_fwd = v1_q_fwd - px(i)/pt
                             endif
                             v2_q_fwd = v2_q_fwd + (px(i)**2 - py(i)**2)/pt**2
                             w_q_fwd = w_q_fwd + 1d0
                         endif
                     endif
                     
                     ! Antiquarks (ityp < 0)
                     if (ityp(i) .lt. 0 .and. ityp(i) .ge. -3) then
                         if (abs(yrap) .lt. 0.5d0) then
                             v1_qbar_mid = v1_qbar_mid + px(i)/pt
                             v2_qbar_mid = v2_qbar_mid + (px(i)**2 - py(i)**2)/pt**2
                             w_qbar_mid = w_qbar_mid + 1d0
                         elseif (abs(yrap) .ge. 0.5d0 .and. abs(yrap) .le. 1.0d0) then
                             if (yrap .gt. 0d0) then
                                 v1_qbar_fwd = v1_qbar_fwd + px(i)/pt
                             else
                                 v1_qbar_fwd = v1_qbar_fwd - px(i)/pt
                             endif
                             v2_qbar_fwd = v2_qbar_fwd + (px(i)**2 - py(i)**2)/pt**2
                             w_qbar_fwd = w_qbar_fwd + 1d0
                         endif
                     endif
                 endif
             endif
         endif
      enddo

      if (w_q_mid .gt. 0d0) then
          v1_q_mid = v1_q_mid / w_q_mid
          v2_q_mid = v2_q_mid / w_q_mid
      endif
      if (w_q_fwd .gt. 0d0) then
          v1_q_fwd = v1_q_fwd / w_q_fwd
          v2_q_fwd = v2_q_fwd / w_q_fwd
      endif
      if (w_qbar_mid .gt. 0d0) then
          v1_qbar_mid = v1_qbar_mid / w_qbar_mid
          v2_qbar_mid = v2_qbar_mid / w_qbar_mid
      endif
      if (w_qbar_fwd .gt. 0d0) then
          v1_qbar_fwd = v1_qbar_fwd / w_qbar_fwd
          v2_qbar_fwd = v2_qbar_fwd / w_qbar_fwd
      endif

      ! 3. Output
      open(92, file='ana/ohm_time_evolution.dat', access='append',
     &     status='unknown')
      write(92, 100) ievt, tcur, max_rho, sum_Uv, sum_gradUv, 
     &               v1_q_mid, v2_q_mid, v1_qbar_mid, v2_qbar_mid,
     &               v1_q_fwd, v2_q_fwd, v1_qbar_fwd, v2_qbar_fwd
 100  format(I6, 12(1x, E14.6))
      close(92)
      
      ! 4. Density Slice Dump (First event only, select times)
      if (ievt .eq. 1) then
          if (abs(tcur - 1.0d0).lt.1d-3 .or. 
     &        abs(tcur - 3.0d0).lt.1d-3 .or. 
     &        abs(tcur - 5.0d0).lt.1d-3 .or. 
     &        abs(tcur - 10.0d0).lt.1d-3) then
              open(93, file='ana/ohm_density_slices.dat', 
     &             access='append', status='unknown')
              write(93,*) '# t = ', tcur
              write(93,*) '# dx dy dz = ', dx, dy, dz
              do ix=1,10
              do iy=1,10
                  write(93,*) ix, iy, rhob(ix,iy,5)
              enddo
              write(93,*) ' '
              enddo
              close(93)
          endif
      endif

      return
      end      
"""

new_content = content[:start_idx] + new_subroutine + "\n" + content[end_idx:]
with open(filepath, 'w') as f:
    f.write(new_content)
print("qmc_diagnostic_dump updated successfully!")
