*KEYWORD
*TITLE
One-element relaxation check of the Ogden card
*INCLUDE
mat_elastomer.k
*CONTROL_TERMINATION
5.0000e-02
*CONTROL_ENERGY
$     HGEN
         2
*DATABASE_GLSTAT
5.0000e-06         3
*DATABASE_NODOUT
5.0000e-06         3
*DATABASE_SPCFORC
5.0000e-06         3
*DATABASE_ELOUT
5.0000e-06         3
*DATABASE_BINARY_D3PLOT
2.5000e-03
*DATABASE_HISTORY_NODE
         5         6         7         8
*DATABASE_HISTORY_SOLID
         1
*PART
elastomer_cube
$      PID     SECID       MID
         1         1         1
*SECTION_SOLID
$    SECID    ELFORM
         1         2
*NODE
       1        0.000000        0.000000        0.000000
       2        1.000000        0.000000        0.000000
       3        1.000000        1.000000        0.000000
       4        0.000000        1.000000        0.000000
       5        0.000000        0.000000        1.000000
       6        1.000000        0.000000        1.000000
       7        1.000000        1.000000        1.000000
       8        0.000000        1.000000        1.000000
*ELEMENT_SOLID
       1       1       1       2       3       4       5       6       7       8
*SET_NODE_LIST_TITLE
bottom_z0
         1
         1         2         3         4
*SET_NODE_LIST_TITLE
face_x0
         2
         1         4         5         8
*SET_NODE_LIST_TITLE
face_y0
         3
         1         2         5         6
*SET_NODE_LIST_TITLE
top_z1
         4
         5         6         7         8
*SET_NODE_LIST_TITLE
face_x1
         5
         2         3         6         7
*SET_NODE_LIST_TITLE
face_y1
         6
         3         4         7         8
*SET_NODE_LIST_TITLE
all_nodes
         7
         1         2         3         4         5         6         7         8
*BOUNDARY_SPC_SET
$     NSID       CID      DOFX      DOFY      DOFZ
         1         0         0         0         1
         2         0         1         0         0
         3         0         0         1         0
*BOUNDARY_PRESCRIBED_MOTION_SET
$     NSID       DOF       VAD      LCID
         4         3         2         1
*DEFINE_CURVE_TITLE
displacement_smoothstep
         1
      0.00000000e+00      0.00000000e+00
      2.50000000e-06      3.62500000e-04
      5.00000000e-06      1.40000000e-03
      7.50000000e-06      3.03750000e-03
      1.00000000e-05      5.20000000e-03
      1.25000000e-05      7.81250000e-03
      1.50000000e-05      1.08000000e-02
      1.75000000e-05      1.40875000e-02
      2.00000000e-05      1.76000000e-02
      2.25000000e-05      2.12625000e-02
      2.50000000e-05      2.50000000e-02
      2.75000000e-05      2.87375000e-02
      3.00000000e-05      3.24000000e-02
      3.25000000e-05      3.59125000e-02
      3.50000000e-05      3.92000000e-02
      3.75000000e-05      4.21875000e-02
      4.00000000e-05      4.48000000e-02
      4.25000000e-05      4.69625000e-02
      4.50000000e-05      4.86000000e-02
      4.75000000e-05      4.96375000e-02
      5.00000000e-05      5.00000000e-02
      5.00000000e-02      5.00000000e-02
*END
