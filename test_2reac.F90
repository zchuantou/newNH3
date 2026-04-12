program test_2reac
  use ZDPlasKin

  implicit none

  ! 通过 COMMON 与预处理器生成的反应率子程序共享催化开关。
  ! 这样即使重新从 NH3.inp 生成 zdplaskin_m.F90，也不需要再手改生成文件。
  double precision :: cat_switch
  common /cat_switch_blk/ cat_switch
  double precision :: plasma_surface_switch
  common /plasma_surface_switch_blk/ plasma_surface_switch

  double precision, parameter :: blzm_k = 1.380649d-23       ! J/K
  double precision, parameter :: q_element = 1.602176634d-19 ! C
  double precision, parameter :: feed_tolerance = 1.0d-12
  double precision, parameter :: tolerance = 1.0d-12

  ! ---------------------------------------------------------------------------
  ! 参数区：后续更换工况时，优先修改这一段
  ! 1. 气相进料组成：x_nh3 + x_h2 + x_n2 必须等于 1
  ! 2. fe_site_density0 是固定催化剂装填量对应的初始 Fe 总位点数密度
  !    它不参与气相进料守恒，也不随 gas_t / pressure 自动缩放
  ! 3. 论文主文默认工况：1 bar, 300 K, 98% N2 / 2% NH3, 3 kHz, 200 ns
  ! 4. 脉冲驱动量是功率密度三角波；E/N 由 p(t) 和 sigma 实时反算
  ! 5. 电子初值默认使用固定种子电子，保留旧的兼容初始化模式
  ! 6. 如果只是想改“论文工况”，通常只需要改这一段和下面的输出开关；
  !    不要优先去动主循环和 contains 里的辅助过程。
  !
  ! 实际修改时可按下面顺序找入口：
  ! - 改模式：只改 simulation_mode
  ! - 改气相进料：只改 x_nh3 / x_h2 / x_n2
  ! - 改催化剂装填量：改 fe_site_density0
  ! - 改温压：只改 gas_t / pressure
  ! - 改总反应时间：优先改 frequency / ipulses；纯热模式也沿用这套时间轴
  ! - 改脉冲宽度或场强上限：改 pulse_width / power_density_peak_target / reduced_field_peak_target
  ! - 改输出：改 enable_* 这一组开关；但纯热模式会自动屏蔽等离子体专用输出
  ! ---------------------------------------------------------------------------

  ! NH3 裂解论文基准气相进料组成
  double precision, parameter :: x_nh3 = 1.0d0
  double precision, parameter :: x_h2  = 0.0d0
  double precision, parameter :: x_n2  = 0.0d0
  ! fe_site_density0 表示初始 Fe 总位点数密度，单位 cm-3。
  ! 这里采用固定绝对值，模拟“催化剂装填量固定”。
  ! 后续即使改 gas_t 或 pressure，初始 Fe 总位点数也不会跟着 n_gas 改变。
  ! 当前默认值取自旧写法 x_fe*n_gas 在 773.15 K、1 atm 下的等效结果。
  double precision, parameter :: fe_site_density0 = 2.71455d17
  ! 三模式开关：
  ! case_pure_discharge         -> plasma_enabled=.true. , catalyst_enabled=.false.
  ! case_plasma_catalytic       -> plasma_enabled=.true. , catalyst_enabled=.true.
  ! case_pure_thermal_catalytic -> plasma_enabled=.false., catalyst_enabled=.true.
  ! 注意：simulation_mode 目前是编译期常量。
  ! 也就是说切模式的方法是“改这里 -> 重新生成/编译”，不是运行时输入。
  integer,          parameter :: case_pure_discharge = 0
  integer,          parameter :: case_plasma_catalytic = 1
  integer,          parameter :: case_pure_thermal_catalytic = 2
  integer,          parameter :: simulation_mode = case_pure_discharge

  ! 气体状态参数
  ! 纯热催化最常改的是 gas_t；若改 pressure，n_gas 会随之自动重算。
  double precision, parameter :: pressure = 101325.0d0 ! Pa
  double precision, parameter :: gas_t = 773.15d0        ! K
  double precision, parameter :: n_gas = pressure / (blzm_k * gas_t) * 1.0d-6 ! cm-3

  ! 放电参数：
  ! 这里保留论文主文明确给出的时间框架默认值：
  ! 300 K, 1 bar, 98% N2 / 2% NH3, 3 kHz, 200 ns, 300 个脉冲
  ! 当前采用固定的三角波功率密度峰值输入。
  ! reduced_field_peak_target 仅作为 E/N 反算时的数值上限，
  ! 用来避免在低导电率极限下把 BOLSIG 推到非物理/不稳定区间。
  ! 若你后续主要是“换论文工况”，通常改 frequency / pulse_width / ipulses /
  ! power_density_peak_target / reduced_field_peak_target；若主要是“调数值稳定性/速度”，通常改 dtime_on /
  ! dtime_off / atol_cfg / rtol_cfg / field_update_tol_td。
  double precision, parameter :: pulse_width = 400e-9
  double precision, parameter :: power_density_peak_target = 2500.0d0 ! W/cm3
  double precision, parameter :: reduced_field_peak_target = 220.0d0
  double precision, parameter :: power_density_floor = 0.0d0 ! W/cm3
  ! 当前生成模块内部的 BOLSIG 网格最小场强是 0.1 Td。
  ! 这里把 0.1 Td 仅保留给“放电段、且低导电率回算失效”时的数值保护；
  ! afterglow 则显式设为 0 Td，避免求解器在余晖阶段继续按 0.1 Td 触发电子活化。
  double precision, parameter :: reduced_field_floor = 1.0d-2 ! Td
  double precision, parameter :: reduced_field_afterglow = 0.0d0 ! Td
  ! 纯热模式下 frequency 和 ipulses 仍然有效，因为程序复用了现有 pulse/cycle 时间轴来表示总反应时间。
  ! 若只想让纯热算得更久或更短，优先改这两个量，而不是去改主循环。
  integer,          parameter :: frequency = 5000
  integer,          parameter :: ipulses = 2078
  double precision, parameter :: dtime_on = 2.0d-11
  double precision, parameter :: dtime_off = 5.0d-8
  ! 纯热模式不要直接跨整个周期积分。
  ! dtime_thermal 建议从 1e-6 s 或更小开始；若仍有收敛问题，再继续减小。
  double precision, parameter :: dtime_thermal = 5.0d-7
  double precision, parameter :: atol_plasma_cfg = 1.0d1
  double precision, parameter :: rtol_plasma_cfg = 1.0d-6
  double precision, parameter :: atol_thermal_cfg = 1.0d0
  double precision, parameter :: rtol_thermal_cfg = 1.0d-8
  double precision, parameter :: sigma_floor = 1.0d-40
  double precision, parameter :: neutral_density_floor = 1.0d-40
  ! BOLSIG+ 在每个新 E/N 点都可能触发一次新的玻尔兹曼求解。
  ! 功率驱动下反算得到的 E/N 仍可能在每个时间步都略有变化。
  ! 这里保留 0.1 Td 更新阈值，把连续波形近似为足够细的阶梯波，
  ! 既保留脉冲轮廓，又显著减少对 BOLSIG+ DLL 的高频调用。
  double precision, parameter :: field_update_tol_td = 2.0d-0
  double precision, parameter :: epp = 0.4d0      ! 保留旧的兼容初始化量
  double precision, parameter :: p_deposition = epp * dble(frequency) * 2.0d3 ! 仅用于 init_from_power

  ! 电子初始密度模式：
  ! init_fixed 直接使用固定种子电子密度；
  ! init_from_power 保留旧代码中的兼容写法，默认不启用
  ! 纯热催化模式下这里可以保持 0；
  ! 纯放电/放电催化模式下若使用 init_fixed，则 ne_init_fixed 必须 > 0。
  ! 如果你切回放电模式后程序一启动就 stop 1，优先先看这里是不是还保持了 0。
  integer,          parameter :: init_fixed = 0
  integer,          parameter :: init_from_power = 1
  integer,          parameter :: electron_init_mode = init_fixed
  double precision, parameter :: ne_init_fixed = 1.0d6! cm-3
  logical,          parameter :: enable_pulse_start_reseed = .true.
  double precision, parameter :: ne_reseed_trigger = 0.0d0 ! cm-3
  double precision, parameter :: ne_reseed_value = 0.0d0 ! cm-3

  ! ---------------------------------------------------------------------------
  ! 输运模型参数：壁损失 / 驻留时间
  ! ---------------------------------------------------------------------------
  ! 设计约束（重要）：
  !   - 所有外部损失项在 test_2reac.F90 主程序层手动施加，
  !     严禁写入 NH3.inp，以防污染 SOURCE_TERMS_MATRIX / ROP 分析。
  !   - 壁损失以指数衰减方式施加：n_new = n_old * exp(-dtimeh / tau)
  !   - 电子不做独立一阶衰减，而是在正/负离子更新后按准中性修正：
  !     n_e = max(Σn_positive - Σn_negative, ne_floor_transport)
  !   - 以下所有 tau 均为 first-pass tuning parameters，不是文献定值，
  !     使用时应根据实验反应器几何和操作条件调整。
  ! ---------------------------------------------------------------------------

  ! --- A. 带电粒子壁损失（默认开启）---
  ! 正离子和负离子（H^-等）统一使用 tau_wall_ion_default 做一阶壁损失。
  ! 电子不单独衰减，而是在正/负离子更新后按准中性重设。
  ! 使用 species_charge(k) 识别离子，覆盖所有正/负离子。
  logical,          parameter :: enable_charge_wall_losses  = .true.
  double precision, parameter :: tau_wall_ion_default       = 5.0d-5   ! s  (100 us)越小，离子往壁面损失越快
  double precision, parameter :: ne_floor_transport         = 0.0d0    ! cm-3

  ! --- B. 驻留时间 / 流动刷新框架（默认关闭）---
  ! 开启后对入口物种 NH3/H2/N2 施加指数松弛：
  !   n(t+dt) = n_eq + (n(t) - n_eq) * exp(-dt / tau_res)
  ! 其中 n_eq = x_species * n_gas（进料平衡密度）。
  ! 关闭时：绝不改变当前 batch 行为和 NH3 转化率定义。
  logical,          parameter :: enable_residence_time_relaxation = .false.
  double precision, parameter :: tau_res                    = 1.0d0    ! s

  ! --- C. 中性自由基 / 亚稳态壁损失（默认关闭）---
  ! 各物种独立 tau，物种若不存在则自动跳过。
  logical,          parameter :: enable_neutral_wall_losses = .false.
  double precision, parameter :: tau_wall_H                = 1.0d-3   ! s
  double precision, parameter :: tau_wall_N                = 1.0d-3   ! s
  double precision, parameter :: tau_wall_NH               = 5.0d-3   ! s
  double precision, parameter :: tau_wall_NH2              = 5.0d-3   ! s

  ! 放电相位、三角波分段和输出文件单元号
  integer,          parameter :: state_discharge = 0
  integer,          parameter :: state_afterglow = 1
  integer,          parameter :: segment_rise = 0
  integer,          parameter :: segment_fall = 1
  integer,          parameter :: segment_afterglow = 2
  integer,          parameter :: unit_fraction = 1
  integer,          parameter :: unit_diag = 2
  integer,          parameter :: unit_final = 3
  integer,          parameter :: unit_pulse_debug = 4
  integer,          parameter :: unit_periodic_state = 20
  integer,          parameter :: unit_target_summary = 21
  integer,          parameter :: unit_target_window = 22
  integer,          parameter :: unit_cycle_rop = 23
  integer,          parameter :: unit_fig7_run_summary = 24
  integer,          parameter :: unit_fig8_species_totals = 25
  integer,          parameter :: unit_fig8_edges = 26
  integer,          parameter :: n_optional_species = 7
  integer,          parameter :: n_periodic_metrics = 4
  integer,          parameter :: n_rop_species = 8
  ! 这组开关主要面向“放电分析”。
  ! 纯热模式下，代码会自动把 periodic/target/Fig7/Fig8/QT 保存这些等离子体专用分析关掉；
  ! 因此你平时可以先按放电需要配置它们，不必为了纯热模式再手动改一遍。
  ! 这两个开关只控制主驱动自己的额外输出文件，不影响 QTPlasKin 的 qt_* 文件。
  ! 下面两个 QT 节流参数会传给生成模块：
  ! qtplaskin_rtol_cfg 控制 qt_conditions/qt_densities 要变化多大才写一行；
  ! qtplaskin_rates_stride_cfg 控制 qt_rates 每隔多少次有效 QT 保存再写一行。
  logical,          parameter :: enable_diag_output = .false.
  logical,          parameter :: enable_pulse_debug = .false.
  logical,          parameter :: enable_periodic_state_check = .true.
  logical,          parameter :: stop_at_periodic_state = .false.
  double precision, parameter :: qtplaskin_rtol_cfg = 1.0d-1
  integer,          parameter :: qtplaskin_rates_stride_cfg = 20
  integer,          parameter :: debug_pulse_limit = 2
  double precision, parameter :: debug_tlocal_limit = 5.0d-8
  ! 这里的“周期稳态”只针对快速等离子体态，不要求 NH3 总转化率也逐脉冲完全不变。
  ! 对当前 batch 式 0D 模型，更合适的是监控 e / N2(A3) / NH4+ / 每脉冲能量是否已进入准周期重复。
  integer,          parameter :: periodic_state_min_pulses = 20
  integer,          parameter :: periodic_state_required_hits = 5
  double precision, parameter :: periodic_state_rtol = 1.0d-2
  double precision, parameter :: periodic_state_floor_e = 1.0d6
  double precision, parameter :: periodic_state_floor_excited = 1.0d6
  double precision, parameter :: periodic_state_floor_ion = 1.0d6
  double precision, parameter :: periodic_state_floor_energy = 1.0d-6
  double precision, parameter :: periodic_state_active_energy_floor = 1.0d-6
  logical,          parameter :: enable_target_window = .true.
  logical,          parameter :: stop_after_target_window = .false.
  double precision, parameter :: target_conversion_pct = 37.6d0
  double precision, parameter :: target_conversion_window_pct = 0.5d0
  double precision, parameter :: representative_pulse_rtol = 5.0d-2
  integer,          parameter :: analysis_pulses_before = 5
  integer,          parameter :: analysis_pulses_after = 5
  integer,          parameter :: target_history_capacity = analysis_pulses_before + 1
  integer,          parameter :: target_window_capacity = analysis_pulses_before + analysis_pulses_after + 1
  integer,          parameter :: target_nh3_conversion_end = 1
  logical,          parameter :: enable_fig7_sensitivity = .true.
  logical,          parameter :: enable_fig8_gas_pathways = .true.
  logical,          parameter :: analysis_force_full_run = .true.
  integer,          parameter :: fig7_perturb_reaction_index = 0
  double precision, parameter :: fig7_perturb_scale = 2.0d0
  integer,          parameter :: fig7_target_metric = target_nh3_conversion_end
  character(len=*), parameter :: fig8_target_species = 'H2'
  logical,          parameter :: fig8_gas_only = .true.
  double precision, parameter :: fig8_solid_edge_pct = 1.0d0
  double precision, parameter :: fig8_dashed_edge_pct = 0.1d0

  ! 物种索引、当前相位状态和可选输出标记
  integer :: i
  integer :: ie, in_atom, in2, in2a3, ih, ih2, inh, inh2, inh3, inh4p, ihm
  integer :: ins, ihs, inhs, inh2s
  integer :: ife, infe, ihfe, inhfe, inh2fe
  integer :: optional_idx(n_optional_species)
  integer :: phase_code, segment_code, step_count
  integer :: last_applied_phase, last_applied_segment
  integer :: periodic_hit_count, completed_pulses
  integer :: rop_species_idx(n_rop_species)
  integer :: target_center_pulse, target_window_start_pulse, target_window_end_pulse
  integer :: target_history_count, target_window_count
  integer :: target_history_pulse(target_history_capacity)
  integer :: target_window_pulse(target_window_capacity)
  integer :: fig8_target_species_idx
  logical :: field_update_needed, trace_debug_step
  logical :: plasma_enabled, catalyst_enabled
  logical :: surface_proxy_enabled, fe_species_enabled
  logical :: enable_pulse_start_reseed_effective
  logical :: enable_diag_output_effective, enable_pulse_debug_effective
  logical :: enable_periodic_state_check_effective, enable_target_window_effective
  logical :: enable_fig7_sensitivity_effective, enable_fig8_gas_pathways_effective
  logical :: enable_qtplaskin_save_effective
  logical :: optional_present(n_optional_species)
  logical, allocatable :: is_gas_heavy(:)
  logical, allocatable :: is_pure_thermal_species_allowed(:)
  logical :: first_field_update
  logical :: nh4p_present, hminus_present, periodic_state_has_prev, periodic_state_reached
  logical :: periodic_metric_active(n_periodic_metrics)
  logical :: pulse_start_reseed_done
  logical :: target_window_found, target_window_complete
  logical :: target_stop_requested
  logical :: target_summary_written
  logical :: analysis_full_run_active
  logical :: stop_after_target_window_effective

  ! 输运模型动态变量
  integer :: nwl_ih, nwl_in, nwl_inh, nwl_inh2, nwl_in2a3
  logical :: nwl_has_h, nwl_has_n, nwl_has_nh, nwl_has_nh2, nwl_has_n2a3
  double precision :: diag_total_pos, diag_total_neg, diag_charge_gap

  ! 初始电子密度、关键组分初值、约化电场与功率驱动变量
  double precision :: density_ini_elec
  double precision :: nh3_init_density, h2_init_density
  double precision :: reduced_field_now, reduced_field_phys_now
  double precision :: reduced_field_target, last_applied_field
  double precision :: power_density_peak, power_density_target
  double precision :: atol_runtime_cfg, rtol_runtime_cfg

  ! 电子输运系数、实际电场和电子温度
  double precision :: mobility_n, mobility_n_now, mobility_si
  double precision :: electron_field_now, electron_field_phys_now, electron_temperature_now

  ! 功率沉积、累计能量、电导率和初始校准量
  double precision :: p_dtcj_old, p_dtcj_now, e_dtcj, ec, sigma_now, sigma0
  double precision :: sigma_for_field, last_valid_sigma
  double precision :: ne, ne0, gas_neutral_density_now, gas_neutral_density_0

  ! 时间推进变量和周期内局部时间
  double precision :: time, time_end, dtimeh
  double precision :: period, pulse_width_half
  double precision :: t_cycle_start, t_next_cycle, t_local, next_transition_local
  double precision :: pulse_time_ns
  double precision :: periodic_metric_value(n_periodic_metrics)
  double precision :: periodic_metric_prev(n_periodic_metrics)
  double precision :: periodic_metric_rel(n_periodic_metrics)
  double precision :: periodic_metric_floor(n_periodic_metrics)
  double precision :: periodic_hminus_value, periodic_hminus_prev, periodic_hminus_rel
  double precision :: periodic_max_rel_change
  double precision :: reaction_rates_now(reactions_max)
  double precision :: source_matrix_now(species_max, reactions_max)
  double precision :: pulse_mean_reaction_rates(reactions_max)
  double precision :: pulse_mean_source_matrix(species_max, reactions_max)
  double precision :: fullrun_integrated_reaction_rates(reactions_max)
  double precision :: fullrun_integrated_source_matrix(species_max, reactions_max)
  double precision :: target_best_delta, target_best_time, target_best_conversion
  double precision :: pulse_duration_now
  double precision :: target_history_time(target_history_capacity)
  double precision :: target_history_duration(target_history_capacity)
  double precision :: target_history_reduced_field(target_history_capacity)
  double precision :: target_history_field(target_history_capacity)
  double precision :: target_history_te(target_history_capacity)
  double precision :: target_history_ec(target_history_capacity)
  double precision :: target_history_max_rel(target_history_capacity)
  double precision :: target_history_conversion(target_history_capacity)
  double precision :: target_history_e(target_history_capacity)
  double precision :: target_history_nh3(target_history_capacity)
  double precision :: target_history_h2(target_history_capacity)
  double precision :: target_history_h(target_history_capacity)
  double precision :: target_history_n(target_history_capacity)
  double precision :: target_history_nh(target_history_capacity)
  double precision :: target_history_nh2(target_history_capacity)
  double precision :: target_history_n2a3(target_history_capacity)
  double precision :: target_history_mean_rrt(reactions_max, target_history_capacity)
  double precision :: target_history_mean_src(n_rop_species, reactions_max, target_history_capacity)
  double precision :: target_window_time(target_window_capacity)
  double precision :: target_window_duration(target_window_capacity)
  double precision :: target_window_reduced_field(target_window_capacity)
  double precision :: target_window_field(target_window_capacity)
  double precision :: target_window_te(target_window_capacity)
  double precision :: target_window_ec(target_window_capacity)
  double precision :: target_window_max_rel(target_window_capacity)
  double precision :: target_window_conversion(target_window_capacity)
  double precision :: target_window_e(target_window_capacity)
  double precision :: target_window_nh3(target_window_capacity)
  double precision :: target_window_h2(target_window_capacity)
  double precision :: target_window_h(target_window_capacity)
  double precision :: target_window_n(target_window_capacity)
  double precision :: target_window_nh(target_window_capacity)
  double precision :: target_window_nh2(target_window_capacity)
  double precision :: target_window_n2a3(target_window_capacity)
  double precision :: target_window_mean_rrt(reactions_max, target_window_capacity)
  double precision :: target_window_mean_src(n_rop_species, reactions_max, target_window_capacity)

  ! 可选输出物种：如果机理中存在，就写入摘要文件。
  ! 想在 out_fraction.dat 里额外跟踪别的“非关键物种”，优先改这里。
  character(species_length), parameter :: optional_targets(n_optional_species) = (/ &
       'H2(v1) ', 'H2(v2) ', 'H2(v3) ', 'N2(v1) ', 'N2(v2) ', 'N2(v3) ', 'N2(V4) ' /)
  character(species_length), parameter :: rop_species_names(n_rop_species) = (/ &
       'e      ', 'NH3    ', 'H2     ', 'H      ', 'N      ', 'NH     ', 'NH2    ', 'N2(A3) ' /)

  write(*, '(/,A)') 'TEST CASE'

  call validate_feed_definition()

  call ZDPlasKin_init()
  call configure_simulation_mode()
  surface_proxy_enabled = .false.
  fe_species_enabled = .false.
  enable_pulse_start_reseed_effective = plasma_enabled .and. enable_pulse_start_reseed
  enable_diag_output_effective = plasma_enabled .and. enable_diag_output
  enable_pulse_debug_effective = plasma_enabled .and. enable_pulse_debug
  enable_periodic_state_check_effective = plasma_enabled .and. enable_periodic_state_check
  enable_target_window_effective = plasma_enabled .and. enable_target_window
  enable_fig7_sensitivity_effective = plasma_enabled .and. enable_fig7_sensitivity
  enable_fig8_gas_pathways_effective = plasma_enabled .and. enable_fig8_gas_pathways
  enable_qtplaskin_save_effective = plasma_enabled
  analysis_full_run_active = plasma_enabled .and. analysis_force_full_run .and. &
       (enable_fig7_sensitivity_effective .or. enable_fig8_gas_pathways_effective)
  stop_after_target_window_effective = enable_target_window_effective .and. stop_after_target_window .and. &
       (.not. analysis_full_run_active)

  ! 初始化后先建立物种索引表，后续不再使用旧机理里的硬编码下标
  call ZDPlasKin_get_species_index('e', ie)
  call ZDPlasKin_get_species_index('N', in_atom)
  call ZDPlasKin_get_species_index('N2', in2)
  call ZDPlasKin_get_species_index('N2(A3)', in2a3)
  call ZDPlasKin_get_species_index('H', ih)
  call ZDPlasKin_get_species_index('H2', ih2)
  call ZDPlasKin_get_species_index('NH', inh)
  call ZDPlasKin_get_species_index('NH2', inh2)
  call ZDPlasKin_get_species_index('NH3', inh3)
  call initialize_surface_proxy_species()
  if (catalyst_enabled) call initialize_fe_species()
  call initialize_optional_species()
  if (enable_periodic_state_check_effective) call initialize_periodic_state_monitor()
  if (enable_target_window_effective) call initialize_target_window_monitor()
  call build_gas_heavy_mask()
  call build_pure_thermal_species_mask()
  call initialize_transport_models()
  fig8_target_species_idx = 0
  if (enable_fig8_gas_pathways_effective) then
    call find_optional_species(fig8_target_species, fig8_target_species_idx, trace_debug_step)
    if (.not. trace_debug_step) then
      write(*, '(A,A,A)') 'ERROR: Figure 8 target species <', trim(fig8_target_species), '> is missing from the current mechanism.'
      stop 1
    end if
  end if
  if (enable_fig7_sensitivity_effective) then
    if (fig7_target_metric /= target_nh3_conversion_end) then
      write(*, '(A,I6)') 'ERROR: unsupported fig7_target_metric = ', fig7_target_metric
      stop 1
    end if
    if (fig7_perturb_reaction_index < 0 .or. fig7_perturb_reaction_index > reactions_max) then
      write(*, '(A,I6)') 'ERROR: fig7_perturb_reaction_index is out of range: ', fig7_perturb_reaction_index
      stop 1
    end if
  end if

  density(:) = 0.0d0
  if (plasma_enabled) then
    call ZDPlasKin_set_conditions(GAS_TEMPERATURE = gas_t, REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_floor)
  else
    call ZDPlasKin_set_conditions(GAS_TEMPERATURE = gas_t, REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_afterglow)
  end if

  ! 初始条件假设：
  ! 1. 气相初始包含论文基准进料 NH3/N2/H2
  ! 2. 表面代理物种 (S) 初值沿用 density(:)=0 的默认值
  ! 3. Fe 相关中间物种仅在机理包含对应物种时才初始化
  ! 4. 采用固定的初始 Fe 总位点数密度，不再随 n_gas 自动缩放
  ! 5. (S) 与 FE/NFE/HFE/NHFE/NH2FE 都不并入 E/N 背景数密度
  call ZDPlasKin_set_density('NH3', x_nh3 * n_gas)
  call ZDPlasKin_set_density('H2', x_h2 * n_gas)
  call ZDPlasKin_set_density('N2', x_n2 * n_gas)
  if (catalyst_enabled .and. fe_species_enabled) then
    call ZDPlasKin_set_density('FE', fe_site_density0)
    call ZDPlasKin_set_density('NFE', 0.0d0)
    call ZDPlasKin_set_density('HFE', 0.0d0)
    call ZDPlasKin_set_density('NHFE', 0.0d0)
    call ZDPlasKin_set_density('NH2FE', 0.0d0)
  end if

  nh3_init_density = x_nh3 * n_gas
  h2_init_density = x_h2 * n_gas
  gas_neutral_density_now = get_gas_heavy_density()
  gas_neutral_density_0 = gas_neutral_density_now

  if (plasma_enabled) then
    atol_runtime_cfg = atol_plasma_cfg
    rtol_runtime_cfg = rtol_plasma_cfg
  else
    atol_runtime_cfg = atol_thermal_cfg
    rtol_runtime_cfg = rtol_thermal_cfg
  end if

  ! 保留全程 QTPlasKin 输出；写出频率在这里通过主程序参数传入。
  call ZDPlasKin_set_config(ATOL = atol_runtime_cfg, RTOL = rtol_runtime_cfg, QTPLASKIN_SAVE = enable_qtplaskin_save_effective, &
       QTPLASKIN_RTOL_IN = qtplaskin_rtol_cfg, QTPLASKIN_RATES_STRIDE_IN = qtplaskin_rates_stride_cfg)
  call ZDPlasKin_reset_reaction_scale()
  if (.not. plasma_enabled) then
    call apply_pure_thermal_reaction_mask()
  else if (enable_fig7_sensitivity_effective .and. fig7_perturb_reaction_index > 0) then
    call ZDPlasKin_set_reaction_scale(fig7_perturb_reaction_index, fig7_perturb_scale)
  end if
  allocate(qtplaskin_user_data(4), qtplaskin_user_names(4))
  ! 向 QTplaskin 额外写入几个用户诊断量：相位、累计能量、实际电场、输入功率密度
  qtplaskin_user_names(1) = 'phase'
  qtplaskin_user_names(2) = 'EC_mJcm3'
  qtplaskin_user_names(3) = 'E_applied_Vpm'
  qtplaskin_user_names(4) = 'Pin_Wcm3'
  qtplaskin_user_data(:) = 0.0d0

  if (plasma_enabled) then
    select case (electron_init_mode)
    case (init_fixed)
      if (.not. (ne_init_fixed > 0.0d0)) then
        write(*, '(A)') 'ERROR: plasma-enabled modes require ne_init_fixed > 0 when electron_init_mode = init_fixed.'
        write(*, '(A)') 'ERROR: set simulation_mode = case_pure_thermal_catalytic, or provide a positive ne_init_fixed, or switch to init_from_power.'
        stop 1
      end if
      density_ini_elec = ne_init_fixed
    case (init_from_power)
      ! 保留旧代码中的功率反推初始化，仅作兼容用途。
      ! 当前正式算例默认使用固定种子电子。
      call ZDPlasKin_set_conditions(REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_peak_target)
      call ZDPlasKin_get_conditions(ELEC_MOBILITY_N = mobility_n)

      ! 迁移率单位沿用旧代码换算，但 N 取气相重粒子总数密度（包含离子，不含电子/表面物种）。
      ! 根据 ZDPlasKin 文档，ELEC_MOBILITY_N 的单位为 cm^-1 V^-1 s^-1。
      mobility_si = get_mobility_si(mobility_n, gas_neutral_density_now)

      if (.not. (mobility_si > 0.0d0)) then
        write(*, '(A)') 'ERROR: invalid ELEC_MOBILITY_N while initializing electrons from power.'
        stop 1
      end if
      electron_field_now = reduced_field_peak_target * gas_neutral_density_now * 1.0d6 * 1.0d-21
      density_ini_elec = p_deposition / (q_element * mobility_si * electron_field_now**2) * 1.0d-6
      if (.not. (density_ini_elec > 0.0d0)) then
        write(*, '(A)') 'ERROR: initial electron density from power is non-positive or undefined.'
        stop 1
      end if
    case default
      write(*, '(A,I3)') 'ERROR: unsupported electron_init_mode = ', electron_init_mode
      stop 1
    end select
    call ZDPlasKin_set_density('e', density_ini_elec)
    ne0 = density_ini_elec
    gas_neutral_density_0 = get_gas_heavy_density()
    call initialize_power_density_peak(gas_neutral_density_0, ne0, sigma0, power_density_peak)
    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_afterglow)
    mobility_n_now = mobility_n
  else
    density_ini_elec = 1.0d-15
    call ZDPlasKin_set_density('e', density_ini_elec)
    ne0 = density_ini_elec
    sigma0 = 0.0d0
    power_density_peak = 0.0d0
    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_afterglow)
    mobility_n_now = 0.0d0
    last_valid_sigma = 0.0d0
  end if
  gas_neutral_density_0 = get_gas_heavy_density()

  ! 输出文件：
  ! out_fraction.dat  每个脉冲结束时的摘要量
  ! out_yanzheng.dat  时间推进过程中的诊断量
  ! out_final.dat     算例结束时的全物种密度
  ! out_pulse_debug.dat 脉冲边界/场更新/时间推进的定点诊断
  open(unit = unit_fraction, file = 'out_fraction.dat', status = 'replace')
  open(unit = unit_final, file = 'out_final.dat', status = 'replace')
  if (enable_diag_output_effective) open(unit = unit_diag, file = 'out_yanzheng.dat', status = 'replace')
  if (enable_pulse_debug_effective) open(unit = unit_pulse_debug, file = 'out_pulse_debug.dat', status = 'replace')
  if (enable_periodic_state_check_effective) open(unit = unit_periodic_state, file = 'out_periodic_state.dat', status = 'replace')
  if (enable_target_window_effective) open(unit = unit_target_summary, file = 'out_target_window_summary.dat', status = 'replace')
  if (enable_target_window_effective) open(unit = unit_target_window, file = 'out_target_window_pulses.dat', status = 'replace')
  if (enable_target_window_effective) open(unit = unit_cycle_rop, file = 'out_cycle_rop.dat', status = 'replace')
  if (enable_fig7_sensitivity_effective) open(unit = unit_fig7_run_summary, file = 'out_fig7_run_summary.dat', status = 'replace')
  if (enable_fig8_gas_pathways_effective) open(unit = unit_fig8_species_totals, &
       file = 'out_fig8_pathway_species_totals.dat', status = 'replace')
  if (enable_fig8_gas_pathways_effective) open(unit = unit_fig8_edges, file = 'out_fig8_pathway_edges.dat', status = 'replace')

  call write_fraction_header(unit_fraction)
  call write_final_header(unit_final)
  if (enable_diag_output_effective) call write_diag_header(unit_diag)
  if (enable_pulse_debug_effective) call write_pulse_debug_header(unit_pulse_debug)
  if (enable_periodic_state_check_effective) call write_periodic_state_header(unit_periodic_state)
  if (enable_target_window_effective) call write_target_window_summary_header(unit_target_summary)
  if (enable_target_window_effective) call write_target_window_header(unit_target_window)
  if (enable_target_window_effective) call write_cycle_rop_header(unit_cycle_rop)
  if (enable_fig7_sensitivity_effective) call write_fig7_run_summary_header(unit_fig7_run_summary)
  if (enable_fig8_gas_pathways_effective) call write_fig8_species_totals_header(unit_fig8_species_totals)
  if (enable_fig8_gas_pathways_effective) call write_fig8_edges_header(unit_fig8_edges)

  ! 打印本次算例的关键初始量，便于先核对工况和初始状态是否正确
  write(*, '(A,1PE12.4)') 'N_gas [cm-3] = ', n_gas
  if (catalyst_enabled .and. fe_species_enabled) then
    write(*, '(A,1PE12.4)') 'Initial Fe site density [cm-3] = ', fe_site_density0
  end if
  write(*, '(A,1PE12.4)') 'N_heavy,0 [cm-3] = ', gas_neutral_density_0
  write(*, '(A,1PE12.4)') 'ne_init [cm-3] = ', density_ini_elec
  write(*, '(A,I1)') 'Simulation mode = ', simulation_mode
  write(*, '(A,I1)') 'Plasma enabled = ', merge(1, 0, plasma_enabled)
  write(*, '(A,I1)') 'Catalyst enabled = ', merge(1, 0, catalyst_enabled)
  write(*, '(A,I1)') 'Pulse-start reseed enabled = ', merge(1, 0, enable_pulse_start_reseed_effective)
  write(*, '(A,1PE12.4)') 'Pulse-start reseed trigger [cm-3] = ', ne_reseed_trigger
  write(*, '(A,1PE12.4)') 'Pulse-start reseed value [cm-3] = ', ne_reseed_value
  write(*, '(A,1PE12.4)') 'E/N cap [Td] = ', reduced_field_peak_target
  write(*, '(A,1PE12.4)') 'sigma0 [S/m] = ', sigma0
  write(*, '(A,1PE12.4)') 'Power density peak [W/cm3] = ', power_density_peak
  write(*, '(A,1PE12.4)') 'ATOL runtime = ', atol_runtime_cfg
  write(*, '(A,1PE12.4)') 'RTOL runtime = ', rtol_runtime_cfg
  if (.not. plasma_enabled) write(*, '(A,1PE12.4)') 'Thermal timestep [s] = ', dtime_thermal
  write(*, '(A,I1)') 'Target conversion window enabled = ', merge(1, 0, enable_target_window_effective)
  write(*, '(A,I1)') 'Figure 7 sensitivity enabled = ', merge(1, 0, enable_fig7_sensitivity_effective)
  write(*, '(A,I1)') 'Figure 8 gas pathways enabled = ', merge(1, 0, enable_fig8_gas_pathways_effective)
  write(*, '(A,I1)') 'Analysis force full run active = ', merge(1, 0, analysis_full_run_active)
  if (enable_fig7_sensitivity_effective) then
    write(*, '(A,I6)') 'Figure 7 perturb reaction index = ', fig7_perturb_reaction_index
    write(*, '(A,1PE12.4)') 'Figure 7 perturb scale = ', fig7_perturb_scale
  end if
  if (enable_fig8_gas_pathways_effective) write(*, '(A,A)') 'Figure 8 target species = ', trim(fig8_target_species)
  write(*, '(A,1PE12.4)') 'Target conversion [pct] = ', target_conversion_pct
  write(*, '(A,1PE12.4)') 'Target conversion window [pct] = ', target_conversion_window_pct
  write(*, '(A,I6)') 'Analysis pulses before target = ', analysis_pulses_before
  write(*, '(A,I6)') 'Analysis pulses after target = ', analysis_pulses_after

  ! 主循环前的状态初始化：
  ! 这一段负责把“积分器状态”和“驱动状态”同时归零。
  ! 如果后续想把仿真改成从非零时间或非零场启动，需要从这里一起改。
  p_dtcj_old = 0.0d0
  p_dtcj_now = 0.0d0
  ec = 0.0d0
  step_count = 0
  time = 0.0d0
  reduced_field_now = reduced_field_afterglow
  reduced_field_phys_now = 0.0d0
  electron_field_now = reduced_field_afterglow * gas_neutral_density_0 * 1.0d6 * 1.0d-21
  electron_field_phys_now = 0.0d0
  electron_temperature_now = 0.0d0
  last_valid_sigma = sigma0
  period = 1.0d0 / dble(frequency)
  pulse_width_half = 0.5d0 * pulse_width
  t_cycle_start = 0.0d0
  t_next_cycle = period
  first_field_update = .true.
  last_applied_field = -1.0d0
  last_applied_phase = -1
  last_applied_segment = -1
  completed_pulses = 0
  periodic_state_reached = .false.
  periodic_max_rel_change = -1.0d0
  target_stop_requested = .false.
  reaction_rates_now(:) = 0.0d0
  source_matrix_now(:,:) = 0.0d0
  fullrun_integrated_reaction_rates(:) = 0.0d0
  fullrun_integrated_source_matrix(:,:) = 0.0d0

  ! =========================
  ! 主时间推进循环
  ! =========================
  ! 外层 do i = 1, ipulses 管脉冲编号；
  ! 内层 do while(...) 管单个脉冲周期内的积分推进。
  ! 若你后续想：
  ! - 改总脉冲数：改 ipulses
  ! - 改周期内相位划分：改 get_waveform_state()
  ! - 改积分步长策略：改 get_step_size()
  ! - 改 E/N 反推规则：改这里和 build_gas_heavy_mask()
  pulse_loop: do i = 1, ipulses
    time_end = t_next_cycle
    ec = 0.0d0
    p_dtcj_old = 0.0d0
    p_dtcj_now = 0.0d0
    pulse_start_reseed_done = .false.
    if (enable_target_window_effective) call reset_stat_accum_quietly()

    do while (time < time_end - tolerance)
      ! 先根据当前周期内时间，判断当前处在三角脉冲的哪一段，
      ! 并得到“输入功率密度”而不是“诊断功率密度”。
      t_local = max(time - t_cycle_start, 0.0d0)
      if (plasma_enabled) then
        call get_waveform_state(t_local, phase_code, segment_code, power_density_target, next_transition_local)

        ! 只在每个脉冲刚进入放电段时检查一次电子种子。
        ! 若余晖把 e 衰减到触发阈值以下，就在脉冲开始前补到设定的预电离水平；
        ! 其余时间不持续干预 e 的自然演化。
        if (enable_pulse_start_reseed_effective .and. phase_code == state_discharge .and. &
            .not. pulse_start_reseed_done) then
          call ZDPlasKin_get_density('e', ne)
          if (ne < ne_reseed_trigger) then
            call ZDPlasKin_set_density('e', ne_reseed_value)
            ne = ne_reseed_value
          end if
          pulse_start_reseed_done = .true.
        end if

        ! 按当前相位和下一个分段切换位置选择时间步
        dtimeh = get_step_size(phase_code, t_local, next_transition_local, time_end - time)
        if (dtimeh <= 0.0d0) exit

        ! 用当前等离子体状态估算 sigma，再按论文公式由 p(t) 反算 E/N。
        ! 这里的 sigma 是“状态量”，power_density_target 才是“驱动量”；
        ! 后续若要保持和论文放电公式一致，应优先改输入功率或背景数密度定义，
        ! 不要把 sigma 直接写成经验常数。
        gas_neutral_density_now = get_gas_heavy_density()
        call ZDPlasKin_get_density('e', ne)

        ! 避免在每个时间步额外调用 ZDPlasKin_get_conditions，
        ! 直接复用上一步求解后缓存下来的电子迁移率，减少对 BOLSIG DLL 的高频触发。
        if (step_count == 0) then
          mobility_n_now = mobility_n
        else
          mobility_n_now = ZDPlasKin_cfg(5)
        end if

        mobility_si = get_mobility_si(mobility_n_now, gas_neutral_density_now)
        if (.not. (mobility_si >= 0.0d0)) mobility_si = 0.0d0
        sigma_now = q_element * (ne * 1.0d6) * mobility_si
        if (.not. (sigma_now >= 0.0d0)) sigma_now = 0.0d0
        ! 只在放电期更新“最近一次有效电导率”。
        ! 如果在长余晖中继续更新，last_valid_sigma 会被电子密度衰减到接近 0 的值污染，
        ! 导致下一脉冲刚起步时按 p = sigma * E^2 反算出异常巨大的 E/N。
        if (phase_code == state_discharge .and. power_density_target > power_density_floor .and. &
            sigma_now > sigma_floor) last_valid_sigma = sigma_now

        ! afterglow 的输入功率密度默认为 0，求解器也显式使用 0 Td。
        ! reduced_field_floor 只用于放电段低导电率时的数值保护，不再用于余晖。
        sigma_for_field = sigma_now
        if (sigma_for_field <= sigma_floor) sigma_for_field = max(last_valid_sigma, sigma0)

        ! 余晖末端和下一脉冲起点都可能处在极低场，导致当前步读取到的 sigma_now 无效。
        ! 这时用上一轮有效电导率作为重燃预测值，避免把后续脉冲永久锁死在 E/N floor。
        if (power_density_target <= power_density_floor) then
          reduced_field_target = reduced_field_afterglow
        else if (sigma_for_field <= sigma_floor .or. gas_neutral_density_now <= neutral_density_floor) then
          reduced_field_target = reduced_field_floor
        else
          electron_field_now = sqrt((power_density_target * 1.0d6) / sigma_for_field)
          reduced_field_target = electron_field_now / (gas_neutral_density_now * 1.0d6) / 1.0d-21
          if (.not. (reduced_field_target > 0.0d0)) reduced_field_target = reduced_field_floor
          ! 固定输入功率在低导电率极限下可能反算出异常高的 E/N；
          ! 这里把 E/N 限制在设定上限内，避免把 BOLSIG 推到非物理/不稳定区间。
          reduced_field_target = min(reduced_field_target, reduced_field_peak_target)
        end if

        field_update_needed = should_update_reduced_field(reduced_field_target, phase_code, segment_code)
        trace_debug_step = should_trace_debug(i, t_local) .or. field_update_needed

        if (enable_pulse_debug_effective .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'PRE_SET', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_target, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        if (field_update_needed) then
          reduced_field_now = reduced_field_target
          call apply_reduced_field_condition(reduced_field_now, phase_code, segment_code)
        else
          reduced_field_now = last_applied_field
        end if

        if (enable_pulse_debug_effective .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'POST_SET', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        ! 对求解器仍保留 afterglow 的最小场强地板，
        ! 但物理外加场/能量沉积只在真正放电段统计。
        if (phase_code == state_discharge .and. power_density_target > power_density_floor) then
          reduced_field_phys_now = reduced_field_now
          electron_field_phys_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21
        else
          reduced_field_phys_now = 0.0d0
          electron_field_phys_now = 0.0d0
        end if

        ! electron_field_now 仍表示“施加给求解器的场”，
        ! electron_field_phys_now 表示“用于能量沉积和外部输出的物理场”。
        electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21
        p_dtcj_now = sigma_now * electron_field_phys_now**2 * 1.0d-6

        ! 把当前相位、累计能量、电场和输入功率密度传给 QTPlasKin 输出
        qtplaskin_user_data(1) = dble(phase_code)
        qtplaskin_user_data(2) = ec
        qtplaskin_user_data(3) = electron_field_phys_now
        qtplaskin_user_data(4) = power_density_target

        if (enable_pulse_debug_effective .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'PRE_TSTEP', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if
      else
        phase_code = state_afterglow
        segment_code = segment_afterglow
        power_density_target = 0.0d0
        next_transition_local = period
        dtimeh = get_step_size(phase_code, t_local, next_transition_local, time_end - time)
        if (dtimeh <= 0.0d0) exit
        reduced_field_target = reduced_field_afterglow
        reduced_field_now = reduced_field_afterglow
        reduced_field_phys_now = 0.0d0
        electron_field_now = 0.0d0
        electron_field_phys_now = 0.0d0
        p_dtcj_now = 0.0d0
        field_update_needed = .false.
        trace_debug_step = .false.
        qtplaskin_user_data(:) = 0.0d0
      end if

      ! 推进一个时间步，时间由主程序显式累加
      call ZDPlasKin_timestep(time, dtimeh)
      time = time + dtimeh

      ! 壁损失 / 输运外部项（不进入 SOURCE_TERMS_MATRIX）
      if (enable_charge_wall_losses .and. plasma_enabled) call apply_charge_wall_losses(dtimeh)
      if (enable_neutral_wall_losses)       call apply_neutral_wall_losses(dtimeh)
      if (enable_residence_time_relaxation) call apply_residence_time_relaxation(dtimeh)

      if (enable_fig8_gas_pathways_effective) call accumulate_full_run_pathway(dtimeh)

      if (plasma_enabled) then
        ! 功率密度公式对应论文式 (2)：dP/dV = J*E = sigma*E^2。
        ! 这里的 p_dtcj_now 是由当前状态和实际施加场反算得到的诊断量，不是脉冲驱动输入。
        e_dtcj = (p_dtcj_old + p_dtcj_now) * dtimeh * 0.5d0 * 1.0d3
        ec = ec + e_dtcj
        p_dtcj_old = p_dtcj_now

        ! 直接复用当前时间步后的电子温度，避免为了打印再额外查询一次输运量
        electron_temperature_now = ZDPlasKin_cfg(4)
        qtplaskin_user_data(1) = dble(phase_code)
        qtplaskin_user_data(2) = ec
        qtplaskin_user_data(3) = electron_field_phys_now
        qtplaskin_user_data(4) = power_density_target

        if (enable_pulse_debug_effective .and. trace_debug_step) then
          call write_pulse_debug_row(unit_pulse_debug, 'POST_TSTEP', i, step_count, time, t_local, phase_code, &
               segment_code, power_density_target, ne, gas_neutral_density_now, mobility_n_now, sigma_now, &
               sigma_for_field, last_valid_sigma, reduced_field_now, last_applied_field, ZDPlasKin_cfg(3), dtimeh, &
               field_update_needed)
        end if

        ! 逐步写出诊断量，便于检查输入功率、波形、相位切换和输运响应。
        ! 若 out_yanzheng.dat 过大，优先保持 enable_diag_output = .false.。
        if (enable_diag_output_effective) then
          call write_diag_row(unit_diag, time, phase_code, power_density_target, reduced_field_phys_now, &
             electron_field_phys_now, electron_temperature_now, p_dtcj_now, ec, dtimeh)
        end if
      else
        electron_temperature_now = 0.0d0
        p_dtcj_old = 0.0d0
        ec = 0.0d0
      end if
      step_count = step_count + 1
      ! 控制台进度打印频率。
      ! 想让终端更安静或更密集，改这里的 100。
      if (mod(step_count, 100) == 0) then
        pulse_time_ns = max(time - t_cycle_start, 0.0d0) * 1.0d9
        write(*, '(1X,A,I6,A,1PE14.7,A,0PF12.3,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,I1)') &
             'pulse=', i, ' t=', time, ' t_local[ns]=', pulse_time_ns, ' NH3=', density(inh3), ' H2=', density(ih2), &
             ' e=', density(ie), ' X_NH3[%]=', get_nh3_conversion(), ' E/N=', reduced_field_phys_now, &
             ' Pin=', power_density_target, ' Te[K]=', electron_temperature_now, ' phase=', phase_code
      end if
    end do

    ! 每个脉冲结束后写一次脉冲级摘要。
    ! 如果你后续做“脉冲对脉冲”的对比，优先看 out_fraction.dat。
    phase_code = state_afterglow
    gas_neutral_density_now = get_gas_heavy_density()
    reduced_field_now = reduced_field_afterglow
    reduced_field_phys_now = 0.0d0
    if (plasma_enabled) then
      electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21
    else
      electron_field_now = 0.0d0
      power_density_target = 0.0d0
      electron_temperature_now = 0.0d0
    end if
    electron_field_phys_now = 0.0d0
    pulse_duration_now = max(time - t_cycle_start, 0.0d0)
    call write_fraction_row(unit_fraction, time, reduced_field_phys_now, phase_code, electron_field_phys_now, electron_temperature_now)
    if (enable_periodic_state_check_effective) call evaluate_periodic_state(i, time, ec, periodic_state_reached, periodic_max_rel_change)
    if (enable_target_window_effective) then
      call ZDPlasKin_get_rates(MEAN_REACTION_RATES = pulse_mean_reaction_rates, &
           MEAN_SOURCE_TERMS_MATRIX = pulse_mean_source_matrix)
      call update_target_window_capture(i, time, reduced_field_phys_now, phase_code, electron_field_phys_now, &
           electron_temperature_now, ec, periodic_max_rel_change, pulse_duration_now, pulse_mean_reaction_rates, &
           pulse_mean_source_matrix, target_stop_requested)
    else
      target_stop_requested = .false.
    end if
    completed_pulses = i
    if (target_stop_requested) then
      exit pulse_loop
    end if
    if (periodic_state_reached .and. stop_at_periodic_state .and. enable_periodic_state_check_effective) then
      write(*, '(A,I6,A,1PE12.4,A,I3,A,1PE12.4)') 'Periodic pulse-state reached at pulse ', i, &
           ' time [s]=', time, ' hits=', periodic_hit_count, ' max_rel=', periodic_max_rel_change
      exit pulse_loop
    end if
    if (i < ipulses) then
      ! 更新下一个周期的起点和终点
      t_cycle_start = t_next_cycle
      t_next_cycle = t_cycle_start + period
    end if
  end do pulse_loop

  if (enable_periodic_state_check_effective) then
    write(*, '(A,I6,A,I1,A,I3)') 'Periodic-state summary: completed_pulses=', completed_pulses, &
         ' reached=', merge(1, 0, periodic_state_reached), ' hits=', periodic_hit_count
  end if

  if (enable_target_window_effective) call finalize_target_window_summary()
  if (enable_fig7_sensitivity_effective) call write_fig7_run_summary(unit_fig7_run_summary)
  if (enable_fig8_gas_pathways_effective) call write_fig8_outputs()

  ! 算例结束后再写一份完整终态，便于保存最终密度分布
  call write_final_row(unit_final, time, reduced_field_phys_now)

  close(unit_fraction)
  close(unit_final)
  if (enable_diag_output_effective) close(unit_diag)
  if (enable_pulse_debug_effective) close(unit_pulse_debug)
  if (enable_periodic_state_check_effective) close(unit_periodic_state)
  if (enable_target_window_effective) close(unit_target_summary)
  if (enable_target_window_effective) close(unit_target_window)
  if (enable_target_window_effective) close(unit_cycle_rop)
  if (enable_fig7_sensitivity_effective) close(unit_fig7_run_summary)
  if (enable_fig8_gas_pathways_effective) close(unit_fig8_species_totals)
  if (enable_fig8_gas_pathways_effective) close(unit_fig8_edges)

contains

  ! ---------------------------------------------------------------------------
  ! 辅助过程区
  ! ---------------------------------------------------------------------------

  subroutine validate_feed_definition()
    ! 检查进料定义是否合理：
    ! 一方面要求气相进料 x_nh3 + x_h2 + x_n2 在容差内等于 1，
    ! 另一方面要求各组分都不能为负。
    ! 初始 Fe 位点数密度由 fe_site_density0 单独控制，不并入气相进料解释。
    double precision :: feed_sum

    feed_sum = x_nh3 + x_h2 + x_n2
    if (abs(feed_sum - 1.0d0) > feed_tolerance) then
      write(*, '(A,1PE12.4)') 'ERROR: x_NH3 + x_H2 + x_N2 must equal 1. Current sum = ', feed_sum
      stop 1
    end if
    if (x_nh3 < 0.0d0 .or. x_h2 < 0.0d0 .or. x_n2 < 0.0d0) then
      write(*, '(A)') 'ERROR: negative gas feed fraction is not allowed.'
      stop 1
    end if
    if (fe_site_density0 < 0.0d0) then
      write(*, '(A)') 'ERROR: fe_site_density0 must be non-negative.'
      stop 1
    end if
  end subroutine validate_feed_definition

  subroutine configure_simulation_mode()
    ! 这里是主程序里一键切换三模式的唯一入口。
    ! 只在这一处决定 plasma_enabled / catalyst_enabled，再由主循环和初始化分支消费。
    ! 同时在这里把机理开关写入 COMMON：
    ! - cat_switch            控制所有 Fe 表面反应总开关
    ! - plasma_surface_switch 只控制 plasma-assisted Fe 表面反应
    ! 若以后你新增第 4 种模式，也应只在这里补映射，不要在主循环里到处写条件分支。
    select case (simulation_mode)
    case (case_pure_discharge)
      cat_switch = 0.0d0
      plasma_surface_switch = 0.0d0
      plasma_enabled = .true.
      catalyst_enabled = .false.
      write(*, '(A)') 'Simulation mode: pure discharge (cat_switch = 0.0d0, plasma_surface_switch = 0.0d0)'
    case (case_plasma_catalytic)
      cat_switch = 1.0d0
      plasma_surface_switch = 1.0d0
      plasma_enabled = .true.
      catalyst_enabled = .true.
      write(*, '(A)') 'Simulation mode: plasma catalytic (cat_switch = 1.0d0, plasma_surface_switch = 1.0d0)'
    case (case_pure_thermal_catalytic)
      cat_switch = 1.0d0
      plasma_surface_switch = 0.0d0
      plasma_enabled = .false.
      catalyst_enabled = .true.
      write(*, '(A)') 'Simulation mode: pure thermal catalytic (cat_switch = 1.0d0, plasma_surface_switch = 0.0d0)'
    case default
      write(*, '(A,I6)') 'ERROR: unsupported simulation_mode = ', simulation_mode
      write(*, '(A)') 'ERROR: use case_pure_discharge, case_plasma_catalytic, or case_pure_thermal_catalytic.'
      stop 1
    end select
  end subroutine configure_simulation_mode

  subroutine initialize_optional_species()
    ! 初始化可选输出物种：
    ! 若某个物种在当前机理中不存在，则只省略对应输出列，不作为错误终止
    integer :: k

    do k = 1, n_optional_species
      call find_optional_species(optional_targets(k), optional_idx(k), optional_present(k))
      if (.not. optional_present(k)) then
        write(*, '(A,A,A)') 'Optional species ', trim(optional_targets(k)), ' not found; omitting this output column.'
      end if
    end do
  end subroutine initialize_optional_species

  subroutine initialize_periodic_state_monitor()
    ! 初始化脉冲级准周期稳态监控：
    ! 这里只比较快速等离子体态，避免把 batch 化学的慢漂移误判成“永远不收敛”。
    periodic_metric_floor(1) = periodic_state_floor_e
    periodic_metric_floor(2) = periodic_state_floor_excited
    periodic_metric_floor(3) = periodic_state_floor_ion
    periodic_metric_floor(4) = periodic_state_floor_energy

    periodic_metric_active(1) = .true.
    periodic_metric_active(2) = .true.
    periodic_metric_active(3) = .false.
    periodic_metric_active(4) = .true.

    periodic_metric_prev(:) = 0.0d0
    periodic_metric_rel(:) = -1.0d0
    periodic_metric_value(:) = 0.0d0
    periodic_hminus_prev = 0.0d0
    periodic_hminus_rel = -1.0d0
    periodic_hminus_value = 0.0d0
    periodic_state_has_prev = .false.
    periodic_state_reached = .false.
    periodic_hit_count = 0
    periodic_max_rel_change = -1.0d0

    call find_optional_species('NH4^+', inh4p, nh4p_present)
    call find_optional_species('H^-', ihm, hminus_present)
    periodic_metric_active(3) = nh4p_present
    if (nh4p_present) then
      write(*, '(A)') 'Periodic-state monitor includes NH4^+.'
    else
      write(*, '(A)') 'NH4^+ not found; periodic-state monitor will use e, N2(A3), and pulse EC only.'
    end if
    if (hminus_present) then
      write(*, '(A)') 'Periodic-state output includes H^-.'
    else
      write(*, '(A)') 'H^- not found; periodic-state output will write 0 and -1 for H^- columns.'
    end if
  end subroutine initialize_periodic_state_monitor

  subroutine initialize_target_window_monitor()
    integer :: k

    rop_species_idx = (/ ie, inh3, ih2, ih, in_atom, inh, inh2, in2a3 /)

    target_center_pulse = -1
    target_window_start_pulse = -1
    target_window_end_pulse = -1
    target_history_count = 0
    target_window_count = 0
    target_window_found = .false.
    target_window_complete = .false.
    target_stop_requested = .false.
    target_summary_written = .false.
    target_best_delta = huge(1.0d0)
    target_best_time = -1.0d0
    target_best_conversion = -1.0d0

    target_history_pulse(:) = 0
    target_window_pulse(:) = 0
    target_history_time(:) = 0.0d0
    target_history_duration(:) = 0.0d0
    target_history_reduced_field(:) = 0.0d0
    target_history_field(:) = 0.0d0
    target_history_te(:) = 0.0d0
    target_history_ec(:) = 0.0d0
    target_history_max_rel(:) = -1.0d0
    target_history_conversion(:) = 0.0d0
    target_history_e(:) = 0.0d0
    target_history_nh3(:) = 0.0d0
    target_history_h2(:) = 0.0d0
    target_history_h(:) = 0.0d0
    target_history_n(:) = 0.0d0
    target_history_nh(:) = 0.0d0
    target_history_nh2(:) = 0.0d0
    target_history_n2a3(:) = 0.0d0
    target_history_mean_rrt(:,:) = 0.0d0
    target_history_mean_src(:,:,:) = 0.0d0
    target_window_time(:) = 0.0d0
    target_window_duration(:) = 0.0d0
    target_window_reduced_field(:) = 0.0d0
    target_window_field(:) = 0.0d0
    target_window_te(:) = 0.0d0
    target_window_ec(:) = 0.0d0
    target_window_max_rel(:) = -1.0d0
    target_window_conversion(:) = 0.0d0
    target_window_e(:) = 0.0d0
    target_window_nh3(:) = 0.0d0
    target_window_h2(:) = 0.0d0
    target_window_h(:) = 0.0d0
    target_window_n(:) = 0.0d0
    target_window_nh(:) = 0.0d0
    target_window_nh2(:) = 0.0d0
    target_window_n2a3(:) = 0.0d0
    target_window_mean_rrt(:,:) = 0.0d0
    target_window_mean_src(:,:,:) = 0.0d0
    pulse_mean_reaction_rates(:) = 0.0d0
    pulse_mean_source_matrix(:,:) = 0.0d0

    do k = 1, n_rop_species
      if (rop_species_idx(k) <= 0) then
        write(*, '(A,A,A)') 'ERROR: target-window ROP species <', trim(rop_species_names(k)), '> is missing.'
        stop 1
      end if
    end do
  end subroutine initialize_target_window_monitor

  subroutine reset_stat_accum_quietly()
    call ZDPlasKin_set_config(SILENCE_MODE = .true., STAT_ACCUM = .true.)
    call ZDPlasKin_set_config(SILENCE_MODE = .false.)
  end subroutine reset_stat_accum_quietly

  subroutine build_selected_mean_source(mean_source_matrix_value, selected_mean_source)
    double precision, intent(in) :: mean_source_matrix_value(species_max, reactions_max)
    double precision, intent(out) :: selected_mean_source(n_rop_species, reactions_max)
    integer :: k

    do k = 1, n_rop_species
      selected_mean_source(k,:) = mean_source_matrix_value(rop_species_idx(k),:)
    end do
  end subroutine build_selected_mean_source

  subroutine push_target_history_snapshot(pulse_index, time_value, pulse_duration_value, reduced_field_value, &
       field_value, te_value, ec_value, max_rel_change_value, mean_reaction_rates_value, selected_mean_source)
    integer, intent(in) :: pulse_index
    double precision, intent(in) :: time_value, pulse_duration_value, reduced_field_value, field_value
    double precision, intent(in) :: te_value, ec_value, max_rel_change_value
    double precision, intent(in) :: mean_reaction_rates_value(reactions_max)
    double precision, intent(in) :: selected_mean_source(n_rop_species, reactions_max)
    integer :: slot

    if (target_history_count >= target_history_capacity) then
      target_history_pulse(1:target_history_capacity-1) = target_history_pulse(2:target_history_capacity)
      target_history_time(1:target_history_capacity-1) = target_history_time(2:target_history_capacity)
      target_history_duration(1:target_history_capacity-1) = target_history_duration(2:target_history_capacity)
      target_history_reduced_field(1:target_history_capacity-1) = target_history_reduced_field(2:target_history_capacity)
      target_history_field(1:target_history_capacity-1) = target_history_field(2:target_history_capacity)
      target_history_te(1:target_history_capacity-1) = target_history_te(2:target_history_capacity)
      target_history_ec(1:target_history_capacity-1) = target_history_ec(2:target_history_capacity)
      target_history_max_rel(1:target_history_capacity-1) = target_history_max_rel(2:target_history_capacity)
      target_history_conversion(1:target_history_capacity-1) = target_history_conversion(2:target_history_capacity)
      target_history_e(1:target_history_capacity-1) = target_history_e(2:target_history_capacity)
      target_history_nh3(1:target_history_capacity-1) = target_history_nh3(2:target_history_capacity)
      target_history_h2(1:target_history_capacity-1) = target_history_h2(2:target_history_capacity)
      target_history_h(1:target_history_capacity-1) = target_history_h(2:target_history_capacity)
      target_history_n(1:target_history_capacity-1) = target_history_n(2:target_history_capacity)
      target_history_nh(1:target_history_capacity-1) = target_history_nh(2:target_history_capacity)
      target_history_nh2(1:target_history_capacity-1) = target_history_nh2(2:target_history_capacity)
      target_history_n2a3(1:target_history_capacity-1) = target_history_n2a3(2:target_history_capacity)
      target_history_mean_rrt(:,1:target_history_capacity-1) = target_history_mean_rrt(:,2:target_history_capacity)
      target_history_mean_src(:,:,1:target_history_capacity-1) = target_history_mean_src(:,:,2:target_history_capacity)
      slot = target_history_capacity
    else
      target_history_count = target_history_count + 1
      slot = target_history_count
    end if

    target_history_pulse(slot) = pulse_index
    target_history_time(slot) = time_value
    target_history_duration(slot) = pulse_duration_value
    target_history_reduced_field(slot) = reduced_field_value
    target_history_field(slot) = field_value
    target_history_te(slot) = te_value
    target_history_ec(slot) = ec_value
    target_history_max_rel(slot) = max_rel_change_value
    target_history_conversion(slot) = get_nh3_conversion()
    target_history_e(slot) = density(ie)
    target_history_nh3(slot) = density(inh3)
    target_history_h2(slot) = density(ih2)
    target_history_h(slot) = density(ih)
    target_history_n(slot) = density(in_atom)
    target_history_nh(slot) = density(inh)
    target_history_nh2(slot) = density(inh2)
    target_history_n2a3(slot) = density(in2a3)
    target_history_mean_rrt(:,slot) = mean_reaction_rates_value(:)
    target_history_mean_src(:,:,slot) = selected_mean_source(:,:)
  end subroutine push_target_history_snapshot

  subroutine get_target_window_role(pulse_index, role_label)
    integer, intent(in) :: pulse_index
    character(16), intent(out) :: role_label

    if (pulse_index < target_center_pulse) then
      role_label = 'pre_window'
    else if (pulse_index == target_center_pulse) then
      role_label = 'target_center'
    else
      role_label = 'post_window'
    end if
  end subroutine get_target_window_role

  subroutine write_target_window_entry(pulse_index, time_value, pulse_duration_value, reduced_field_value, &
       field_value, te_value, ec_value, max_rel_change_value, conversion_value, e_value, nh3_value, h2_value, &
       h_value, n_value, nh_value, nh2_value, n2a3_value, mean_reaction_rates_value, selected_mean_source)
    integer, intent(in) :: pulse_index
    double precision, intent(in) :: time_value, pulse_duration_value, reduced_field_value, field_value
    double precision, intent(in) :: te_value, ec_value, max_rel_change_value, conversion_value, e_value
    double precision, intent(in) :: nh3_value, h2_value, h_value, n_value, nh_value, nh2_value, n2a3_value
    double precision, intent(in) :: mean_reaction_rates_value(reactions_max)
    double precision, intent(in) :: selected_mean_source(n_rop_species, reactions_max)
    character(16) :: role_label
    integer :: slot, j, k

    if (target_window_count >= target_window_capacity) return

    slot = target_window_count + 1
    target_window_count = slot
    call get_target_window_role(pulse_index, role_label)

    target_window_pulse(slot) = pulse_index
    target_window_time(slot) = time_value
    target_window_duration(slot) = pulse_duration_value
    target_window_reduced_field(slot) = reduced_field_value
    target_window_field(slot) = field_value
    target_window_te(slot) = te_value
    target_window_ec(slot) = ec_value
    target_window_max_rel(slot) = max_rel_change_value
    target_window_conversion(slot) = conversion_value
    target_window_e(slot) = e_value
    target_window_nh3(slot) = nh3_value
    target_window_h2(slot) = h2_value
    target_window_h(slot) = h_value
    target_window_n(slot) = n_value
    target_window_nh(slot) = nh_value
    target_window_nh2(slot) = nh2_value
    target_window_n2a3(slot) = n2a3_value
    target_window_mean_rrt(:,slot) = mean_reaction_rates_value(:)
    target_window_mean_src(:,:,slot) = selected_mean_source(:,:)

    write(unit_target_window, '(I8,1X,A16,16(1X,1PE16.8))') pulse_index, trim(role_label), time_value, &
         pulse_duration_value, conversion_value, e_value, nh3_value, h2_value, h_value, n_value, nh_value, &
         nh2_value, n2a3_value, reduced_field_value, field_value, te_value, ec_value, max_rel_change_value

    do j = 1, reactions_max
      do k = 1, n_rop_species
        write(unit_cycle_rop, '(I8,1X,A16,1X,1PE16.8,1X,I4,1X,A35,1X,A7,4(1X,1PE16.8))') &
             pulse_index, trim(role_label), time_value, j, trim(reaction_sign(j)), trim(rop_species_names(k)), &
             mean_reaction_rates_value(j), mean_reaction_rates_value(j) * pulse_duration_value, &
             selected_mean_source(k,j), selected_mean_source(k,j) * pulse_duration_value
      end do
    end do
  end subroutine write_target_window_entry

  subroutine flush_target_history_to_window()
    integer :: slot

    do slot = 1, target_history_count
      if (target_history_pulse(slot) < target_window_start_pulse) cycle
      if (target_history_pulse(slot) > target_window_end_pulse) cycle
      call write_target_window_entry(target_history_pulse(slot), target_history_time(slot), &
           target_history_duration(slot), target_history_reduced_field(slot), target_history_field(slot), &
           target_history_te(slot), target_history_ec(slot), target_history_max_rel(slot), &
           target_history_conversion(slot), target_history_e(slot), target_history_nh3(slot), &
           target_history_h2(slot), target_history_h(slot), target_history_n(slot), target_history_nh(slot), &
           target_history_nh2(slot), target_history_n2a3(slot), target_history_mean_rrt(:,slot), &
           target_history_mean_src(:,:,slot))
      if (target_history_pulse(slot) == target_center_pulse) exit
    end do
  end subroutine flush_target_history_to_window

  subroutine update_target_window_capture(pulse_index, time_value, reduced_field_value, phase_value, field_value, &
       te_value, ec_value, max_rel_change_value, pulse_duration_value, mean_reaction_rates_value, &
       mean_source_matrix_value, stop_now)
    integer, intent(in) :: pulse_index, phase_value
    double precision, intent(in) :: time_value, reduced_field_value, field_value, te_value, ec_value
    double precision, intent(in) :: max_rel_change_value, pulse_duration_value
    double precision, intent(in) :: mean_reaction_rates_value(reactions_max)
    double precision, intent(in) :: mean_source_matrix_value(species_max, reactions_max)
    logical, intent(out) :: stop_now
    double precision :: conversion_value, delta_value
    double precision :: selected_mean_source(n_rop_species, reactions_max)
    integer :: expected_count, center_slot

    stop_now = .false.
    if (.not. enable_target_window_effective) return
    if (phase_value /= state_afterglow) return

    call build_selected_mean_source(mean_source_matrix_value, selected_mean_source)
    conversion_value = get_nh3_conversion()
    delta_value = abs(conversion_value - target_conversion_pct)

    if (delta_value < target_best_delta) then
      target_best_delta = delta_value
      target_best_time = time_value
      target_best_conversion = conversion_value
    end if

    if (.not. target_window_found) then
      call push_target_history_snapshot(pulse_index, time_value, pulse_duration_value, reduced_field_value, &
           field_value, te_value, ec_value, max_rel_change_value, mean_reaction_rates_value, selected_mean_source)

      if (delta_value <= target_conversion_window_pct) then
        target_window_found = .true.
        target_center_pulse = pulse_index
        target_window_start_pulse = max(1, pulse_index - analysis_pulses_before)
        target_window_end_pulse = min(ipulses, pulse_index + analysis_pulses_after)
        call flush_target_history_to_window()
      end if
    else if (.not. target_window_complete) then
      if (pulse_index > target_center_pulse .and. pulse_index <= target_window_end_pulse) then
        call write_target_window_entry(pulse_index, time_value, pulse_duration_value, reduced_field_value, &
             field_value, te_value, ec_value, max_rel_change_value, conversion_value, density(ie), density(inh3), &
             density(ih2), density(ih), density(in_atom), density(inh), density(inh2), density(in2a3), &
             mean_reaction_rates_value, selected_mean_source)
      end if
    end if

    if (target_window_found .and. .not. target_window_complete) then
      expected_count = target_window_end_pulse - target_window_start_pulse + 1
      if (target_window_count >= expected_count) then
        target_window_complete = .true.
        center_slot = 0
        do expected_count = 1, target_window_count
          if (target_window_pulse(expected_count) == target_center_pulse) then
            center_slot = expected_count
            exit
          end if
        end do
        write(*, '(A,I6,A,1PE12.4,A,I6,A,I6)') 'Target conversion window captured at pulse ', &
             target_center_pulse, ' time [s]=', target_window_time(max(center_slot, 1)), ' start=', &
             target_window_start_pulse, ' end=', target_window_end_pulse
        if (stop_after_target_window_effective) stop_now = .true.
      end if
    end if
  end subroutine update_target_window_capture

  subroutine initialize_surface_proxy_species()
    ! N(S)/H(S)/NH(S)/NH2(S) 作为一个“要么全有、要么全无”的集合处理，
    ! 这样驱动能兼容旧的 (S) 代理机理和新的显式 Fe 表面机理。
    logical :: proxy_present(4)
    integer :: proxy_count

    call find_optional_species('N(S)', ins, proxy_present(1))
    call find_optional_species('H(S)', ihs, proxy_present(2))
    call find_optional_species('NH(S)', inhs, proxy_present(3))
    call find_optional_species('NH2(S)', inh2s, proxy_present(4))

    proxy_count = count(proxy_present)
    if (proxy_count == 0) then
      surface_proxy_enabled = .false.
      write(*, '(A)') 'Surface proxy species (S) not found; continuing without (S) state tracking.'
      return
    end if

    if (proxy_count /= size(proxy_present)) then
      write(*, '(A)') 'ERROR: (S) surface proxy species set is incomplete in the current mechanism.'
      write(*, '(A)') 'ERROR: expected N(S), H(S), NH(S), and NH2(S) to be either all present or all absent.'
      stop 1
    end if

    surface_proxy_enabled = .true.
    write(*, '(A)') 'Surface proxy species (S) detected and tracked.'
  end subroutine initialize_surface_proxy_species

  subroutine initialize_fe_species()
    ! FE/NFE/HFE/NHFE/NH2FE 被当作一个“要么全有、要么全无”的集合处理。
    ! 这样同一个驱动能同时兼容：
    ! 1. 纯气相/(S) 表面代理机理
    ! 2. 含 Fe 位点的催化表面机理
    logical :: fe_present(5)
    integer :: fe_count

    call find_optional_species('FE', ife, fe_present(1))
    call find_optional_species('NFE', infe, fe_present(2))
    call find_optional_species('HFE', ihfe, fe_present(3))
    call find_optional_species('NHFE', inhfe, fe_present(4))
    call find_optional_species('NH2FE', inh2fe, fe_present(5))

    fe_count = count(fe_present)
    if (fe_count == 0) then
      fe_species_enabled = .false.
      write(*, '(A)') 'Fe surface species not found; running without Fe state initialization.'
      return
    end if

    if (fe_count /= size(fe_present)) then
      write(*, '(A)') 'ERROR: Fe surface species set is incomplete in the current mechanism.'
      write(*, '(A)') 'ERROR: expected FE, NFE, HFE, NHFE, and NH2FE to be either all present or all absent.'
      stop 1
    end if

    fe_species_enabled = .true.
    write(*, '(A)') 'Fe surface species detected; initialization enabled.'
  end subroutine initialize_fe_species

  subroutine find_optional_species(target_name, species_index, found)
    ! 在当前机理物种表中按名称查找可选物种，
    ! 找到后返回对应索引；找不到则保留 found = .false.
    character(*), intent(in) :: target_name
    integer,      intent(out) :: species_index
    logical,      intent(out) :: found
    integer :: k

    species_index = 0
    found = .false.
    do k = 1, species_max
      if (trim(normalize_name(target_name)) == trim(normalize_name(species_name(k)))) then
        species_index = k
        found = .true.
        exit
      end if
    end do
  end subroutine find_optional_species

  function normalize_name(name_in) result(name_out)
    ! 统一物种名格式：左对齐并转成大写，
    ! 这样比较时不受前导空格和大小写差异影响
    character(*), intent(in) :: name_in
    character(species_length) :: name_out
    integer :: k, code

    name_out = adjustl(name_in)
    do k = 1, len_trim(name_out)
      code = iachar(name_out(k:k))
      if (code >= 97 .and. code <= 122) name_out(k:k) = achar(code - 32)
    end do
  end function normalize_name

  subroutine build_gas_heavy_mask()
    ! 构造“气相重粒子”掩码
    ! 这里定义的 N 统计气相中的中性粒子和正/负离子。
    ! 电子以及表面/催化剂相关态都不并入 E/N 背景数密度。
    ! 其中 (S) 物种参与反应体系，但不属于这里用于 E/N 换算的气相背景数密度。
    ! 如果你以后发现 E/N 明显不对，先检查这里是否把不该计入背景数密度的物种算进去了。
    integer :: k
    character(species_length) :: species_name_norm

    if (allocated(is_gas_heavy)) deallocate(is_gas_heavy)
    allocate(is_gas_heavy(species_max))

    do k = 1, species_max
      species_name_norm = normalize_name(species_name(k))
      is_gas_heavy(k) = .true.

      if (trim(species_name_norm) == 'E') is_gas_heavy(k) = .false.
      if (index(species_name_norm, '(S)') > 0) is_gas_heavy(k) = .false.

      select case (trim(species_name_norm))
      case ('FE', 'NH3FE', 'NH2FE', 'NHFE', 'NFE', 'HFE')
        is_gas_heavy(k) = .false.
      end select
    end do
  end subroutine build_gas_heavy_mask

  subroutine build_pure_thermal_species_mask()
    ! 纯热催化模式下，只保留当前机理里的：
    ! 1. 基态中性气相物种 N / N2 / H / H2 / NH / NH2 / NH3
    ! 2. 显式 Fe 表面态 NH3FE / NH2FE / NHFE / NFE / HFE / FE
    ! 旧版 (S) 代理物种、所有电子、离子、振动态、电子激发态/亚稳态一律禁用。
    integer :: k
    character(species_length) :: species_name_norm

    if (allocated(is_pure_thermal_species_allowed)) deallocate(is_pure_thermal_species_allowed)
    allocate(is_pure_thermal_species_allowed(species_max))

    do k = 1, species_max
      species_name_norm = normalize_name(species_name(k))
      is_pure_thermal_species_allowed(k) = .false.

      select case (trim(species_name_norm))
      case ('N', 'N2', 'H', 'H2', 'NH', 'NH2', 'NH3', 'NH3FE', 'NH2FE', 'NHFE', 'NFE', 'HFE', 'FE')
        is_pure_thermal_species_allowed(k) = .true.
      end select
    end do
  end subroutine build_pure_thermal_species_mask

  subroutine apply_pure_thermal_reaction_mask()
    ! 用反应源矩阵识别“哪些反应涉及非纯热物种”，
    ! 然后在纯热模式下把这些反应的 scale 设为 0。
    ! 这样 e / ion / 激发态是在“根源上不参与反应”，
    ! 而不是反应后再把它们的密度清零。
    double precision :: unit_reaction_rates(reactions_max)
    double precision :: reaction_source_template(species_max, reactions_max)
    integer :: reaction_idx, species_idx, disabled_count
    logical :: disable_reaction

    unit_reaction_rates(:) = 1.0d0
    call ZDPlasKin_reac_source_matrix(unit_reaction_rates, reaction_source_template)

    disabled_count = 0
    do reaction_idx = 1, reactions_max
      disable_reaction = .false.

      ! 纯热模式下所有 BOLSIG 电子碰撞过程一律关闭。
      if (index(adjustl(reaction_sign(reaction_idx)), 'bolsig:') == 1) then
        disable_reaction = .true.
      else
        do species_idx = 1, species_max
          if (abs(reaction_source_template(species_idx, reaction_idx)) <= 0.0d0) cycle
          if (.not. is_pure_thermal_species_allowed(species_idx)) then
            disable_reaction = .true.
            exit
          end if
        end do
      end if

      if (disable_reaction) then
        call ZDPlasKin_set_reaction_scale(reaction_idx, 0.0d0)
        disabled_count = disabled_count + 1
      end if
    end do

    write(*, '(A,I6,A,I6)') 'Pure thermal reaction mask disabled ', disabled_count, ' / ', reactions_max
  end subroutine apply_pure_thermal_reaction_mask

  double precision function get_gas_heavy_density()
    ! 累加气相重粒子（中性粒子 + 正/负离子）的数密度，作为 E/N 换算中的背景数密度
    integer :: k

    get_gas_heavy_density = 0.0d0
    do k = 1, species_max
      if (is_gas_heavy(k)) get_gas_heavy_density = get_gas_heavy_density + density(k)
    end do
  end function get_gas_heavy_density

  double precision function get_mobility_si(mobility_n_value, neutral_density_value)
    ! ELEC_MOBILITY_N 的单位沿用当前代码：cm^-1 V^-1 s^-1。
    ! 这里仅复用已有换算链，把它换成 SI 迁移率 m^2 V^-1 s^-1。
    double precision, intent(in) :: mobility_n_value, neutral_density_value

    if (neutral_density_value <= neutral_density_floor) then
      get_mobility_si = -1.0d0
    else
      get_mobility_si = mobility_n_value * 100.0d0 / (neutral_density_value * 1.0d6)
    end if
  end function get_mobility_si

  subroutine initialize_power_density_peak(neutral_density_0, electron_density_0, sigma_0_value, power_density_peak_value)
    ! 计算初始参考电导率，并把三角波峰值功率密度设置为显式输入值。
    double precision, intent(in) :: neutral_density_0, electron_density_0
    double precision, intent(out) :: sigma_0_value, power_density_peak_value
    double precision :: mobility_si_local, mobility_n_local

    if (neutral_density_0 <= neutral_density_floor) then
      write(*, '(A)') 'ERROR: initial gas-heavy density is non-positive; cannot initialize power density peak.'
      stop 1
    end if

    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_peak_target)
    call ZDPlasKin_get_conditions(ELEC_MOBILITY_N = mobility_n_local)
    mobility_n = mobility_n_local

    mobility_si_local = get_mobility_si(mobility_n_local, neutral_density_0)
    if (.not. (mobility_si_local > 0.0d0)) then
      write(*, '(A)') 'ERROR: invalid initial ELEC_MOBILITY_N while initializing power density peak.'
      stop 1
    end if

    sigma_0_value = q_element * (electron_density_0 * 1.0d6) * mobility_si_local
    if (.not. (sigma_0_value > sigma_floor)) then
      write(*, '(A)') 'ERROR: initial conductivity is non-positive; cannot initialize power density peak.'
      stop 1
    end if

    power_density_peak_value = power_density_peak_target
    if (.not. (power_density_peak_value > power_density_floor)) then
      write(*, '(A)') 'ERROR: configured power density peak is non-positive.'
      stop 1
    end if
  end subroutine initialize_power_density_peak

  subroutine get_waveform_state(t_local_value, phase_value, segment_value, power_density_value, next_transition_value)
    ! 根据周期内局部时间，给出当前相位、所在分段和目标输入功率密度
    double precision, intent(in) :: t_local_value
    integer, intent(out) :: phase_value, segment_value
    double precision, intent(out) :: power_density_value, next_transition_value

    if (t_local_value < pulse_width_half - tolerance) then
      phase_value = state_discharge
      segment_value = segment_rise
      power_density_value = power_density_floor + (power_density_peak - power_density_floor) * &
           max(t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width_half
    else if (t_local_value < pulse_width - tolerance) then
      phase_value = state_discharge
      segment_value = segment_fall
      power_density_value = power_density_floor + (power_density_peak - power_density_floor) * &
           max(pulse_width - t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width
    else
      phase_value = state_afterglow
      segment_value = segment_afterglow
      power_density_value = power_density_floor
      next_transition_value = period
    end if
  end subroutine get_waveform_state

  logical function should_update_reduced_field(reduced_field_value, phase_value, segment_value)
    ! 仅当相位切换、分段切换，或 E/N 变化超过阈值时才重新 set_conditions
    ! 这样可以减少不必要的 BOLSIG 重求解，同时不改变目标波形
    double precision, intent(in) :: reduced_field_value
    integer, intent(in) :: phase_value, segment_value

    should_update_reduced_field = .false.
    if (first_field_update) then
      should_update_reduced_field = .true.
      return
    end if

    if (phase_value /= last_applied_phase) then
      should_update_reduced_field = .true.
      return
    end if

    if (segment_value /= last_applied_segment) then
      should_update_reduced_field = .true.
      return
    end if

    if (abs(reduced_field_value - last_applied_field) > field_update_tol_td) then
      should_update_reduced_field = .true.
    end if
  end function should_update_reduced_field

  subroutine apply_reduced_field_condition(reduced_field_value, phase_value, segment_value)
    ! 对 REDUCED_FIELD 的常规时序更新不使用 SOFT_RESET。
    ! readme.pdf 明确不建议规律性调用 SOFT_RESET；
    ! 同时 ZDPlasKin_timestep() 内部在 cfg 改变时会自行把 vode_istate 置为 1，
    ! 因而这里只需正常 set_conditions 即可。
    double precision, intent(in) :: reduced_field_value
    integer, intent(in) :: phase_value, segment_value

    call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_value)

    first_field_update = .false.
    last_applied_field = reduced_field_value
    last_applied_phase = phase_value
    last_applied_segment = segment_value
  end subroutine apply_reduced_field_condition

  double precision function get_step_size(phase_value, t_local_value, next_transition_value, remaining_time_value)
    ! 放电段和余晖段使用不同步长，并保证不跨过下一个分段边界
    integer, intent(in) :: phase_value
    double precision, intent(in) :: t_local_value, next_transition_value, remaining_time_value

    if (.not. plasma_enabled) then
      get_step_size = dtime_thermal
    else if (phase_value == state_discharge) then
      get_step_size = dtime_on
    else
      get_step_size = dtime_off
    end if
    get_step_size = min(get_step_size, max(next_transition_value - t_local_value, 0.0d0))
    get_step_size = min(get_step_size, max(remaining_time_value, 0.0d0))
  end function get_step_size

  double precision function get_nh3_conversion()
    ! 按论文定义返回 NH3 转化率，统一用百分数表示
    if (nh3_init_density > 0.0d0) then
      get_nh3_conversion = 100.0d0 * (nh3_init_density - density(inh3)) / nh3_init_density
    else
      get_nh3_conversion = 0.0d0
    end if
  end function get_nh3_conversion

  double precision function get_h2_net_generation()
    ! H2 净生成量定义为当前 H2 密度减去初始 H2 密度
    get_h2_net_generation = density(ih2) - h2_init_density
  end function get_h2_net_generation

  subroutine collect_periodic_state_metrics(pulse_energy_value, metric_values)
    double precision, intent(in) :: pulse_energy_value
    double precision, intent(out) :: metric_values(n_periodic_metrics)

    metric_values(1) = density(ie)
    metric_values(2) = density(in2a3)
    if (nh4p_present) then
      metric_values(3) = density(inh4p)
    else
      metric_values(3) = 0.0d0
    end if
    metric_values(4) = pulse_energy_value
  end subroutine collect_periodic_state_metrics

  subroutine evaluate_periodic_state(pulse_index, time_value, pulse_energy_value, reached_state, max_rel_change)
    integer, intent(in) :: pulse_index
    double precision, intent(in) :: time_value, pulse_energy_value
    logical, intent(out) :: reached_state
    double precision, intent(out) :: max_rel_change
    integer :: k
    double precision :: denom, delta_value

    reached_state = .false.
    max_rel_change = -1.0d0
    if (.not. enable_periodic_state_check_effective) return

    call collect_periodic_state_metrics(pulse_energy_value, periodic_metric_value)
    periodic_metric_rel(:) = -1.0d0
    if (hminus_present) then
      periodic_hminus_value = density(ihm)
    else
      periodic_hminus_value = 0.0d0
    end if
    periodic_hminus_rel = -1.0d0

    if (periodic_state_has_prev) then
      max_rel_change = 0.0d0
      do k = 1, n_periodic_metrics
        if (.not. periodic_metric_active(k)) cycle
        denom = max(abs(periodic_metric_value(k)), abs(periodic_metric_prev(k)), periodic_metric_floor(k))
        delta_value = abs(periodic_metric_value(k) - periodic_metric_prev(k))
        periodic_metric_rel(k) = delta_value / denom
        max_rel_change = max(max_rel_change, periodic_metric_rel(k))
      end do
      if (hminus_present) then
        denom = max(abs(periodic_hminus_value), abs(periodic_hminus_prev), periodic_state_floor_ion)
        delta_value = abs(periodic_hminus_value - periodic_hminus_prev)
        periodic_hminus_rel = delta_value / denom
      end if

      if (pulse_index >= periodic_state_min_pulses .and. max_rel_change <= periodic_state_rtol .and. &
          pulse_energy_value > periodic_state_active_energy_floor) then
        periodic_hit_count = periodic_hit_count + 1
      else
        periodic_hit_count = 0
      end if
      reached_state = periodic_hit_count >= periodic_state_required_hits
    else
      periodic_hit_count = 0
    end if

    call write_periodic_state_row(unit_periodic_state, pulse_index, time_value, max_rel_change, reached_state)
    periodic_metric_prev(:) = periodic_metric_value(:)
    periodic_hminus_prev = periodic_hminus_value
    periodic_state_has_prev = .true.
    periodic_state_reached = reached_state
  end subroutine evaluate_periodic_state

  logical function should_trace_debug(pulse_index, t_local_value)
    integer, intent(in) :: pulse_index
    double precision, intent(in) :: t_local_value

    should_trace_debug = enable_pulse_debug_effective .and. pulse_index <= debug_pulse_limit .and. &
         t_local_value <= debug_tlocal_limit
  end function should_trace_debug

  subroutine write_fraction_header(iunit)
    ! 摘要文件表头：对应每个脉冲结束时写出的摘要量
    integer, intent(in) :: iunit
    integer :: k

    write(iunit, '(A)', advance = 'no') 'pulse_end_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_phase'
    write(iunit, '(1X,A)', advance = 'no') 'e'
    write(iunit, '(1X,A)', advance = 'no') 'NH3'
    write(iunit, '(1X,A)', advance = 'no') 'H2'
    write(iunit, '(1X,A)', advance = 'no') 'H'
    write(iunit, '(1X,A)', advance = 'no') 'N'
    write(iunit, '(1X,A)', advance = 'no') 'NH'
    write(iunit, '(1X,A)', advance = 'no') 'NH2'
    write(iunit, '(1X,A)', advance = 'no') 'N2(A3)'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_Te_K'
    if (surface_proxy_enabled) then
      write(iunit, '(1X,A)', advance = 'no') 'N(S)'
      write(iunit, '(1X,A)', advance = 'no') 'H(S)'
      write(iunit, '(1X,A)', advance = 'no') 'NH(S)'
      write(iunit, '(1X,A)', advance = 'no') 'NH2(S)'
    end if
    if (fe_species_enabled) then
      write(iunit, '(1X,A)', advance = 'no') 'FE'
      write(iunit, '(1X,A)', advance = 'no') 'NFE'
      write(iunit, '(1X,A)', advance = 'no') 'HFE'
      write(iunit, '(1X,A)', advance = 'no') 'NHFE'
      write(iunit, '(1X,A)', advance = 'no') 'NH2FE'
    end if
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,A)', advance = 'no') trim(optional_targets(k))
    end do
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_NH3_conversion_pct'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_H2_net_generation'
    write(iunit, '(1X,A)', advance = 'no') 'total_positive_ions'
    write(iunit, '(1X,A)', advance = 'no') 'total_negative_ions'
    write(iunit, '(1X,A)') 'charge_gap'
  end subroutine write_fraction_header

  subroutine write_diag_header(iunit)
    ! 诊断文件表头：区分输入功率密度与诊断回算功率
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'time_s'
    write(iunit, '(1X,A)', advance = 'no') 'phase'
    write(iunit, '(1X,A)', advance = 'no') 'imposed_power_Wpcm3'
    write(iunit, '(1X,A)', advance = 'no') 'E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'Te_K'
    if (surface_proxy_enabled) then
      write(iunit, '(1X,A)', advance = 'no') 'N(S)'
      write(iunit, '(1X,A)', advance = 'no') 'H(S)'
      write(iunit, '(1X,A)', advance = 'no') 'NH(S)'
      write(iunit, '(1X,A)', advance = 'no') 'NH2(S)'
    end if
    write(iunit, '(1X,A)', advance = 'no') 'joule_power_Wpcm3'
    write(iunit, '(1X,A)', advance = 'no') 'EC_mJpcm3'
    write(iunit, '(1X,A)') 'dtime_s'
  end subroutine write_diag_header

  subroutine write_pulse_debug_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)') 'evt p s time tloc ph sg upd pow ne nn mu sig sigf sigl en_t en_a en_l cfg dt'
  end subroutine write_pulse_debug_header

  subroutine write_periodic_state_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'pulse'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'e'
    write(iunit, '(1X,A)', advance = 'no') 'e_rel'
    write(iunit, '(1X,A)', advance = 'no') 'N2(A3)'
    write(iunit, '(1X,A)', advance = 'no') 'N2(A3)_rel'
    write(iunit, '(1X,A)', advance = 'no') 'NH4+'
    write(iunit, '(1X,A)', advance = 'no') 'NH4+_rel'
    write(iunit, '(1X,A)', advance = 'no') 'H^-'
    write(iunit, '(1X,A)', advance = 'no') 'H^-_rel'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_EC_mJcm3'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_EC_rel'
    write(iunit, '(1X,A)', advance = 'no') 'max_rel_change'
    write(iunit, '(1X,A)', advance = 'no') 'consecutive_hits'
    write(iunit, '(1X,A)', advance = 'no') 'required_hits'
    write(iunit, '(1X,A)', advance = 'no') 'rtol'
    write(iunit, '(1X,A)', advance = 'no') 'min_pulses'
    write(iunit, '(1X,A)', advance = 'no') 'nh4_present'
    write(iunit, '(1X,A)', advance = 'no') 'reached_state'
    write(iunit, '(1X,A)', advance = 'no') 'total_positive_ions'
    write(iunit, '(1X,A)', advance = 'no') 'total_negative_ions'
    write(iunit, '(1X,A)') 'charge_gap'
  end subroutine write_periodic_state_header

  subroutine write_target_window_summary_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'target_found'
    write(iunit, '(1X,A)', advance = 'no') 'target_conversion_pct'
    write(iunit, '(1X,A)', advance = 'no') 'target_window_pct'
    write(iunit, '(1X,A)', advance = 'no') 'target_center_pulse'
    write(iunit, '(1X,A)', advance = 'no') 'target_center_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'target_center_conversion_pct'
    write(iunit, '(1X,A)', advance = 'no') 'target_window_start_pulse'
    write(iunit, '(1X,A)', advance = 'no') 'target_window_end_pulse'
    write(iunit, '(1X,A)', advance = 'no') 'captured_pulses'
    write(iunit, '(1X,A)', advance = 'no') 'best_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'best_conversion_pct'
    write(iunit, '(1X,A)', advance = 'no') 'best_abs_delta_pct'
    write(iunit, '(1X,A)', advance = 'no') 'representative_valid'
    write(iunit, '(1X,A)', advance = 'no') 'rep_max_rel_e'
    write(iunit, '(1X,A)', advance = 'no') 'rep_max_rel_n2a3'
    write(iunit, '(1X,A)', advance = 'no') 'rep_max_rel_ec'
    write(iunit, '(1X,A)') 'rep_max_rel_delta_nh3'
  end subroutine write_target_window_summary_header

  subroutine write_target_window_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'pulse'
    write(iunit, '(1X,A)', advance = 'no') 'role'
    write(iunit, '(1X,A)', advance = 'no') 'time_s'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_duration_s'
    write(iunit, '(1X,A)', advance = 'no') 'conversion_pct'
    write(iunit, '(1X,A)', advance = 'no') 'e'
    write(iunit, '(1X,A)', advance = 'no') 'NH3'
    write(iunit, '(1X,A)', advance = 'no') 'H2'
    write(iunit, '(1X,A)', advance = 'no') 'H'
    write(iunit, '(1X,A)', advance = 'no') 'N'
    write(iunit, '(1X,A)', advance = 'no') 'NH'
    write(iunit, '(1X,A)', advance = 'no') 'NH2'
    write(iunit, '(1X,A)', advance = 'no') 'N2(A3)'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_Te_K'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_EC_mJcm3'
    write(iunit, '(1X,A)') 'periodic_max_rel'
  end subroutine write_target_window_header

  subroutine write_cycle_rop_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'pulse'
    write(iunit, '(1X,A)', advance = 'no') 'role'
    write(iunit, '(1X,A)', advance = 'no') 'time_s'
    write(iunit, '(1X,A)', advance = 'no') 'reaction_index'
    write(iunit, '(1X,A)', advance = 'no') 'reaction_sign'
    write(iunit, '(1X,A)', advance = 'no') 'rop_species'
    write(iunit, '(1X,A)', advance = 'no') 'mean_reaction_rate'
    write(iunit, '(1X,A)', advance = 'no') 'pulse_integrated_reaction'
    write(iunit, '(1X,A)', advance = 'no') 'mean_source_term'
    write(iunit, '(1X,A)') 'pulse_integrated_source'
  end subroutine write_cycle_rop_header

  subroutine write_fig7_run_summary_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)') 'reaction_index|reaction_sign|reaction_family|scale_factor|target_metric|metric_value'
  end subroutine write_fig7_run_summary_header

  subroutine write_fig8_species_totals_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)') 'species|is_target|total_generation|total_consumption|net_change'
  end subroutine write_fig8_species_totals_header

  subroutine write_fig8_edges_header(iunit)
    integer, intent(in) :: iunit

    write(iunit, '(A)') 'source_species|target_species|reaction_index|reaction_sign|reaction_family|' // &
         'reaction_integrated_flux|source_consumed_integrated|target_generated_integrated|edge_integrated_flux'
  end subroutine write_fig8_edges_header

  logical function is_electron_collision_reaction(reaction_index)
    integer, intent(in) :: reaction_index

    is_electron_collision_reaction = .false.
    if (reaction_index < 1 .or. reaction_index > reactions_max) return
    is_electron_collision_reaction = index(adjustl(reaction_sign(reaction_index)), 'bolsig:') == 1
  end function is_electron_collision_reaction

  logical function is_excited_reaction_sign(reaction_label)
    character(*), intent(in) :: reaction_label

    is_excited_reaction_sign = index(reaction_label, '(V') > 0 .or. index(reaction_label, '(A') > 0 .or. &
         index(reaction_label, '(B') > 0 .or. index(reaction_label, '(C') > 0 .or. &
         index(reaction_label, '(2D') > 0 .or. index(reaction_label, '(2P') > 0
  end function is_excited_reaction_sign

  character(32) function get_reaction_family(reaction_index)
    integer, intent(in) :: reaction_index
    character(reactions_length) :: reaction_label

    get_reaction_family = 'gas_heavy'
    if (reaction_index < 1 .or. reaction_index > reactions_max) return

    reaction_label = adjustl(reaction_sign(reaction_index))
    if (is_electron_collision_reaction(reaction_index)) then
      get_reaction_family = 'electron_collision'
    else if (index(reaction_label, '(S)') > 0) then
      get_reaction_family = 'surface'
    else if (is_excited_reaction_sign(reaction_label)) then
      get_reaction_family = 'excited'
    end if
  end function get_reaction_family

  logical function is_path_species_index(species_index)
    integer, intent(in) :: species_index
    character(species_length) :: species_name_norm

    is_path_species_index = .false.
    if (species_index < 1 .or. species_index > species_max) return
    species_name_norm = normalize_name(species_name(species_index))
    if (trim(species_name_norm) == 'E') return

    if (fig8_gas_only) then
      if (.not. allocated(is_gas_heavy)) return
      is_path_species_index = is_gas_heavy(species_index)
    else
      is_path_species_index = .true.
    end if
  end function is_path_species_index

  double precision function get_fig7_target_value()
    select case (fig7_target_metric)
    case (target_nh3_conversion_end)
      get_fig7_target_value = get_nh3_conversion()
    case default
      get_fig7_target_value = -1.0d0
    end select
  end function get_fig7_target_value

  subroutine accumulate_full_run_pathway(dt_value)
    double precision, intent(in) :: dt_value

    if (.not. enable_fig8_gas_pathways_effective) return
    if (dt_value <= 0.0d0) return

    call ZDPlasKin_get_rates(REACTION_RATES = reaction_rates_now, SOURCE_TERMS_MATRIX = source_matrix_now)
    fullrun_integrated_reaction_rates(:) = fullrun_integrated_reaction_rates(:) + reaction_rates_now(:) * dt_value
    fullrun_integrated_source_matrix(:,:) = fullrun_integrated_source_matrix(:,:) + source_matrix_now(:,:) * dt_value
  end subroutine accumulate_full_run_pathway

  subroutine write_fig7_run_summary(iunit)
    integer, intent(in) :: iunit
    character(reactions_length) :: reaction_label
    character(32) :: family_label
    character(32) :: metric_label
    double precision :: metric_value, scale_value

    metric_label = 'X_NH3_end_pct'
    metric_value = get_fig7_target_value()
    if (fig7_perturb_reaction_index > 0) then
      reaction_label = trim(adjustl(reaction_sign(fig7_perturb_reaction_index)))
      family_label = get_reaction_family(fig7_perturb_reaction_index)
      scale_value = fig7_perturb_scale
    else
      reaction_label = 'BASELINE'
      family_label = 'baseline'
      scale_value = 1.0d0
    end if

    write(iunit, '(I0,"|",A,"|",A,"|",1PE16.8,"|",A,"|",1PE16.8)') fig7_perturb_reaction_index, &
         trim(adjustl(reaction_label)), trim(adjustl(family_label)), scale_value, trim(metric_label), metric_value
    flush(iunit)
  end subroutine write_fig7_run_summary

  subroutine write_fig8_outputs()
    integer :: species_idx, reaction_idx, source_idx, target_idx
    logical :: target_found_local
    double precision :: total_generation, total_consumption, net_change
    double precision :: source_consumed, target_generated, total_product_generation, edge_flux

    target_found_local = .false.

    do species_idx = 1, species_max
      if (.not. is_path_species_index(species_idx)) cycle
      total_generation = 0.0d0
      total_consumption = 0.0d0
      do reaction_idx = 1, reactions_max
        total_generation = total_generation + max(fullrun_integrated_source_matrix(species_idx, reaction_idx), 0.0d0)
        total_consumption = total_consumption + max(-fullrun_integrated_source_matrix(species_idx, reaction_idx), 0.0d0)
      end do
      net_change = total_generation - total_consumption
      if (total_generation <= 0.0d0 .and. total_consumption <= 0.0d0 .and. abs(net_change) <= 0.0d0) cycle
      if (species_idx == fig8_target_species_idx) target_found_local = .true.
      write(unit_fig8_species_totals, '(A,"|",I1,"|",1PE16.8,"|",1PE16.8,"|",1PE16.8)') &
           trim(species_name(species_idx)), merge(1, 0, species_idx == fig8_target_species_idx), &
           total_generation, total_consumption, net_change
    end do
    flush(unit_fig8_species_totals)

    do reaction_idx = 1, reactions_max
      total_product_generation = 0.0d0
      do target_idx = 1, species_max
        if (.not. is_path_species_index(target_idx)) cycle
        total_product_generation = total_product_generation + max(fullrun_integrated_source_matrix(target_idx, reaction_idx), 0.0d0)
      end do
      if (total_product_generation <= 0.0d0) cycle

      do source_idx = 1, species_max
        if (.not. is_path_species_index(source_idx)) cycle
        source_consumed = max(-fullrun_integrated_source_matrix(source_idx, reaction_idx), 0.0d0)
        if (source_consumed <= 0.0d0) cycle

        do target_idx = 1, species_max
          if (.not. is_path_species_index(target_idx)) cycle
          if (target_idx == source_idx) cycle
          target_generated = max(fullrun_integrated_source_matrix(target_idx, reaction_idx), 0.0d0)
          if (target_generated <= 0.0d0) cycle

          edge_flux = source_consumed * target_generated / total_product_generation
          if (edge_flux <= 0.0d0) cycle

          write(unit_fig8_edges, '(A,"|",A,"|",I0,"|",A,"|",A,"|",1PE16.8,"|",1PE16.8,"|",1PE16.8,"|",1PE16.8)') &
               trim(species_name(source_idx)), trim(species_name(target_idx)), reaction_idx, &
               trim(adjustl(reaction_sign(reaction_idx))), trim(adjustl(get_reaction_family(reaction_idx))), &
               fullrun_integrated_reaction_rates(reaction_idx), source_consumed, target_generated, edge_flux
        end do
      end do
    end do
    flush(unit_fig8_edges)

    if (.not. target_found_local) then
      write(*, '(A,A,A)') 'WARNING: Figure 8 target species <', trim(fig8_target_species), &
           '> did not appear in the gas-only pathway totals.'
    end if
  end subroutine write_fig8_outputs

  subroutine write_final_header(iunit)
    ! 终态文件表头：时间、最终 E/N 和机理中的全部物种
    integer, intent(in) :: iunit
    integer :: k

    write(iunit, '(A)', advance = 'no') 'final_time_s'
    write(iunit, '(1X,A)', advance = 'no') 'final_E_over_N_Td'
    do k = 1, species_max
      if (trim(normalize_name(species_name(k))) == 'E') then
        write(iunit, '(1X,A)', advance = 'no') 'e'
      else
        write(iunit, '(1X,A)', advance = 'no') trim(species_name(k))
      end if
    end do
    write(iunit, *)
  end subroutine write_final_header

  subroutine write_fraction_row(iunit, time_value, reduced_field_value, phase_value, field_value, te_value)
    ! 写入一个脉冲结束时的摘要行，便于做脉冲级统计和后处理
    integer, intent(in) :: iunit, phase_value
    double precision, intent(in) :: time_value, reduced_field_value, field_value, te_value
    integer :: k

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') field_value
    write(iunit, '(1X,I2)', advance = 'no') phase_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ie)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ih2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ih)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(in_atom)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(in2a3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') te_value
    if (surface_proxy_enabled) then
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ins)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihs)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhs)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2s)
    end if
    if (fe_species_enabled) then
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ife)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(infe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihfe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhfe)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2fe)
    end if
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,1PE16.8)', advance = 'no') density(optional_idx(k))
    end do
    write(iunit, '(1X,1PE16.8)', advance = 'no') get_nh3_conversion()
    write(iunit, '(1X,1PE16.8)', advance = 'no') get_h2_net_generation()
    ! 输运诊断列
    call ZDPlasKin_get_density_total(ALL_ION_POSITIVE=diag_total_pos, ALL_ION_NEGATIVE=diag_total_neg)
    diag_charge_gap = diag_total_pos - diag_total_neg - density(ie)
    write(iunit, '(1X,1PE16.8)', advance = 'no') diag_total_pos
    write(iunit, '(1X,1PE16.8)', advance = 'no') diag_total_neg
    write(iunit, '(1X,1PE16.8)') diag_charge_gap
  end subroutine write_fraction_row

  subroutine write_diag_row(iunit, time_value, phase_value, imposed_power_value, reduced_field_value, &
       field_value, te_value, joule_power_value, ec_value, dtime_value)
    ! 写入单步诊断信息，主要用于检查输入功率、波形、相位和输运响应
    integer, intent(in) :: iunit, phase_value
    double precision, intent(in) :: time_value, imposed_power_value, reduced_field_value, field_value
    double precision, intent(in) :: te_value, joule_power_value, ec_value, dtime_value

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,I2)', advance = 'no') phase_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') imposed_power_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') te_value
    if (surface_proxy_enabled) then
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ins)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihs)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhs)
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2s)
    end if
    write(iunit, '(1X,1PE16.8)', advance = 'no') joule_power_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') ec_value
    write(iunit, '(1X,1PE16.8)') dtime_value
  end subroutine write_diag_row

  subroutine write_pulse_debug_row(iunit, event_label, pulse_index, step_index, time_value, t_local_value, &
       phase_value, segment_value, power_value, ne_value, neutral_density_value, mobility_value, sigma_value, &
       sigma_field_value, sigma_last_value, target_field_value, applied_field_value, cfg_field_value, dtime_value, &
       update_needed)
    integer, intent(in) :: iunit, pulse_index, step_index, phase_value, segment_value
    character(*), intent(in) :: event_label
    double precision, intent(in) :: time_value, t_local_value, power_value, ne_value, neutral_density_value
    double precision, intent(in) :: mobility_value, sigma_value, sigma_field_value, sigma_last_value
    double precision, intent(in) :: target_field_value, applied_field_value, cfg_field_value, dtime_value
    logical, intent(in) :: update_needed

    write(iunit, *) trim(event_label), pulse_index, step_index, time_value, t_local_value, phase_value, &
         segment_value, merge(1, 0, update_needed), power_value, ne_value, neutral_density_value, mobility_value, &
         sigma_value, sigma_field_value, sigma_last_value, target_field_value, applied_field_value, cfg_field_value, &
         dtime_value
    flush(iunit)
  end subroutine write_pulse_debug_row

  subroutine write_final_row(iunit, time_value, reduced_field_value)
    ! 写入算例结束时的全物种终态，便于保存最终密度分布
    integer, intent(in) :: iunit
    double precision, intent(in) :: time_value, reduced_field_value
    integer :: k

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    do k = 1, species_max
      write(iunit, '(1X,1PE16.8)', advance = 'no') density(k)
    end do
    write(iunit, *)
  end subroutine write_final_row

  subroutine write_periodic_state_row(iunit, pulse_index, time_value, max_rel_change_value, reached_state)
    integer, intent(in) :: iunit, pulse_index
    double precision, intent(in) :: time_value, max_rel_change_value
    logical, intent(in) :: reached_state

    write(iunit, '(I8)', advance = 'no') pulse_index
    write(iunit, '(1X,1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_value(1)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_rel(1)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_value(2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_rel(2)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_value(3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_rel(3)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_hminus_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_hminus_rel
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_value(4)
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_metric_rel(4)
    write(iunit, '(1X,1PE16.8)', advance = 'no') max_rel_change_value
    write(iunit, '(1X,I6)', advance = 'no') periodic_hit_count
    write(iunit, '(1X,I6)', advance = 'no') periodic_state_required_hits
    write(iunit, '(1X,1PE16.8)', advance = 'no') periodic_state_rtol
    write(iunit, '(1X,I6)', advance = 'no') periodic_state_min_pulses
    write(iunit, '(1X,I1)', advance = 'no') merge(1, 0, nh4p_present)
    write(iunit, '(1X,I1)', advance = 'no') merge(1, 0, reached_state)
    ! 输运诊断列
    call ZDPlasKin_get_density_total(ALL_ION_POSITIVE=diag_total_pos, ALL_ION_NEGATIVE=diag_total_neg)
    diag_charge_gap = diag_total_pos - diag_total_neg - density(ie)
    write(iunit, '(1X,1PE16.8)', advance = 'no') diag_total_pos
    write(iunit, '(1X,1PE16.8)', advance = 'no') diag_total_neg
    write(iunit, '(1X,1PE16.8)') diag_charge_gap
    flush(iunit)
  end subroutine write_periodic_state_row

  double precision function compute_relative_change(value_a, value_b)
    double precision, intent(in) :: value_a, value_b
    double precision :: denom

    denom = max(abs(value_a), abs(value_b), 1.0d-30)
    compute_relative_change = abs(value_a - value_b) / denom
  end function compute_relative_change

  subroutine evaluate_representative_pulse(rep_valid, rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3)
    logical, intent(out) :: rep_valid
    double precision, intent(out) :: rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3
    integer :: center_slot, slot, prev_slot
    double precision :: center_delta_nh3, slot_delta_nh3

    rep_valid = .false.
    rep_rel_e = -1.0d0
    rep_rel_n2a3 = -1.0d0
    rep_rel_ec = -1.0d0
    rep_rel_delta_nh3 = -1.0d0
    center_slot = 0

    do slot = 1, target_window_count
      if (target_window_pulse(slot) == target_center_pulse) then
        center_slot = slot
        exit
      end if
    end do
    if (center_slot <= 0) return
    if (target_window_count < 3) return
    if (center_slot <= 1 .or. center_slot >= target_window_count) return

    rep_rel_e = 0.0d0
    rep_rel_n2a3 = 0.0d0
    rep_rel_ec = 0.0d0
    rep_rel_delta_nh3 = 0.0d0
    center_delta_nh3 = max(target_window_nh3(center_slot-1) - target_window_nh3(center_slot), 0.0d0)

    do slot = max(1, center_slot-1), min(target_window_count, center_slot+1)
      if (slot == center_slot) cycle
      rep_rel_e = max(rep_rel_e, compute_relative_change(target_window_e(center_slot), target_window_e(slot)))
      rep_rel_n2a3 = max(rep_rel_n2a3, compute_relative_change(target_window_n2a3(center_slot), target_window_n2a3(slot)))
      rep_rel_ec = max(rep_rel_ec, compute_relative_change(target_window_ec(center_slot), target_window_ec(slot)))

      prev_slot = max(slot-1, 1)
      if (prev_slot /= slot) then
        slot_delta_nh3 = max(target_window_nh3(prev_slot) - target_window_nh3(slot), 0.0d0)
        rep_rel_delta_nh3 = max(rep_rel_delta_nh3, compute_relative_change(center_delta_nh3, slot_delta_nh3))
      end if
    end do

    rep_valid = max(rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3) <= representative_pulse_rtol
  end subroutine evaluate_representative_pulse

  subroutine finalize_target_window_summary()
    logical :: rep_valid
    double precision :: rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3
    integer :: center_slot
    double precision :: center_time_value, center_conversion_value

    if (.not. enable_target_window_effective) return
    if (target_summary_written) return

    call evaluate_representative_pulse(rep_valid, rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3)

    center_slot = 0
    if (target_window_found) then
      do center_slot = 1, target_window_count
        if (target_window_pulse(center_slot) == target_center_pulse) exit
      end do
      if (center_slot > target_window_count) center_slot = 0
    end if

    center_time_value = -1.0d0
    center_conversion_value = -1.0d0
    if (center_slot > 0) then
      center_time_value = target_window_time(center_slot)
      center_conversion_value = target_window_conversion(center_slot)
    end if

    write(unit_target_summary, '(I1,2(1X,1PE16.8),1X,I8,1X,1PE16.8,1X,1PE16.8,2(1X,I8),1X,I8,3(1X,1PE16.8),1X,I1,4(1X,1PE16.8))') &
         merge(1, 0, target_window_found), target_conversion_pct, target_conversion_window_pct, target_center_pulse, &
         center_time_value, center_conversion_value, target_window_start_pulse, &
         target_window_end_pulse, target_window_count, target_best_time, target_best_conversion, target_best_delta, &
         merge(1, 0, rep_valid), rep_rel_e, rep_rel_n2a3, rep_rel_ec, rep_rel_delta_nh3
    flush(unit_target_summary)
    target_summary_written = .true.
  end subroutine finalize_target_window_summary

  ! ===========================================================================
  ! 输运模型子程序
  ! ===========================================================================

  ! ---------------------------------------------------------------------------
  ! 输运模型初始化：查找壁损失目标物种、打印配置
  ! ---------------------------------------------------------------------------
  subroutine initialize_transport_models()
    ! 查找中性壁损失目标物种索引（不存在则自动跳过，不报错退出）
    call find_optional_species('H', nwl_ih, nwl_has_h)
    call find_optional_species('N', nwl_in, nwl_has_n)
    call find_optional_species('NH', nwl_inh, nwl_has_nh)
    call find_optional_species('NH2', nwl_inh2, nwl_has_nh2)
    call find_optional_species('N2(A3)', nwl_in2a3, nwl_has_n2a3)

    write(*, '(/,A)') '--- Transport model configuration ---'
    write(*, '(A,I1)') 'Charge wall losses enabled       = ', merge(1, 0, enable_charge_wall_losses)
    if (enable_charge_wall_losses) then
      write(*, '(A,1PE12.4)') '  tau_wall_ion_default [s]       = ', tau_wall_ion_default
      write(*, '(A,1PE12.4)') '  ne_floor_transport [cm-3]      = ', ne_floor_transport
    end if
    write(*, '(A,I1)') 'Neutral wall losses enabled      = ', merge(1, 0, enable_neutral_wall_losses)
    if (enable_neutral_wall_losses) then
      if (nwl_has_h)    write(*, '(A,1PE12.4)') '  tau_wall_H    [s] = ', tau_wall_H
      if (nwl_has_n)    write(*, '(A,1PE12.4)') '  tau_wall_N    [s] = ', tau_wall_N
      if (nwl_has_nh)   write(*, '(A,1PE12.4)') '  tau_wall_NH   [s] = ', tau_wall_NH
      if (nwl_has_nh2)  write(*, '(A,1PE12.4)') '  tau_wall_NH2  [s] = ', tau_wall_NH2
    end if
    write(*, '(A,I1)') 'Residence time relaxation enabled = ', merge(1, 0, enable_residence_time_relaxation)
    if (enable_residence_time_relaxation) then
      write(*, '(A,1PE12.4)') '  tau_res [s] = ', tau_res
    end if
    write(*, '(A,/)') '--- End transport config ---'
  end subroutine initialize_transport_models

  ! ---------------------------------------------------------------------------
  ! A. 带电粒子壁损失 + 电子准中性修正
  ! ---------------------------------------------------------------------------
  ! 设计原则：
  !   1. 使用 species_charge(k) 识别正/负离子，比字符串匹配更可靠。
  !      覆盖所有正离子 (H^+, H2^+, H3^+, N^+, N2^+, N3^+, N4^+,
  !      NH^+, NH2^+, NH3^+, NH4^+, N2H^+) 和负离子 (H^-)。
  !   2. 所有正离子和负离子统一施加 exp(-dt/tau_wall_ion_default) 衰减。
  !   3. 电子不做独立一阶衰减，而是在离子更新完后按准中性修正：
  !      n_e = max(Σn_positive - Σn_negative, ne_floor_transport)
  !   4. 跳过 species_electrons 和 charge=0 的中性物种。
  !   5. 使用指数形式，保证不出现负密度。
  ! ---------------------------------------------------------------------------
  subroutine apply_charge_wall_losses(dt)
    double precision, intent(in) :: dt
    integer :: k
    double precision :: decay_ion, n_pos_total, n_neg_total, ne_new

    decay_ion = exp(-dt / tau_wall_ion_default)

    ! 第一步：衰减所有正离子和负离子（不含电子）
    do k = 1, species_max
      if (k == species_electrons) cycle
      if (species_charge(k) == 0) cycle
      if (density(k) <= 0.0d0) cycle
      density(k) = density(k) * decay_ion
    end do

    ! 第二步：准中性修正电子密度
    call ZDPlasKin_get_density_total(ALL_ION_POSITIVE=n_pos_total, ALL_ION_NEGATIVE=n_neg_total)
    ne_new = max(n_pos_total - n_neg_total, ne_floor_transport)
    density(species_electrons) = ne_new
  end subroutine apply_charge_wall_losses

  ! ---------------------------------------------------------------------------
  ! C. 中性自由基 / 亚稳态壁损失
  ! ---------------------------------------------------------------------------
  ! 各物种独立 tau，使用指数形式保证不出现负密度。
  ! 物种若不存在则自动跳过（nwl_has_* = .false.）。
  ! 使用嵌套 if 避免 Fortran .and. 不保证短路求值导致的越界访问。
  ! ---------------------------------------------------------------------------
  subroutine apply_neutral_wall_losses(dt)
    double precision, intent(in) :: dt

    if (nwl_has_h) then
      if (density(nwl_ih) > 0.0d0) density(nwl_ih) = density(nwl_ih) * exp(-dt / tau_wall_H)
    end if
    if (nwl_has_n) then
      if (density(nwl_in) > 0.0d0) density(nwl_in) = density(nwl_in) * exp(-dt / tau_wall_N)
    end if
    if (nwl_has_nh) then
      if (density(nwl_inh) > 0.0d0) density(nwl_inh) = density(nwl_inh) * exp(-dt / tau_wall_NH)
    end if
    if (nwl_has_nh2) then
      if (density(nwl_inh2) > 0.0d0) density(nwl_inh2) = density(nwl_inh2) * exp(-dt / tau_wall_NH2)
    end if
  end subroutine apply_neutral_wall_losses

  ! ---------------------------------------------------------------------------
  ! B. 驻留时间 / 流动刷新
  ! ---------------------------------------------------------------------------
  ! 对入口物种施加指数松弛到进料平衡：
  !   n(t+dt) = n_eq + (n(t) - n_eq) * exp(-dt / tau_res)
  ! 关闭时此子程序不被调用，不影响 batch 行为和 NH3 转化率定义。
  ! ---------------------------------------------------------------------------
  subroutine apply_residence_time_relaxation(dt)
    double precision, intent(in) :: dt
    double precision :: decay_res, n_eq

    decay_res = exp(-dt / tau_res)

    ! NH3
    n_eq = x_nh3 * n_gas
    density(inh3) = n_eq + (density(inh3) - n_eq) * decay_res

    ! H2
    n_eq = x_h2 * n_gas
    density(ih2) = n_eq + (density(ih2) - n_eq) * decay_res

    ! N2
    n_eq = x_n2 * n_gas
    density(in2) = n_eq + (density(in2) - n_eq) * decay_res
  end subroutine apply_residence_time_relaxation

  ! ---------------------------------------------------------------------------
  ! 输运诊断辅助函数
  ! ---------------------------------------------------------------------------
  double precision function get_total_positive_ion_density()
    double precision :: val
    call ZDPlasKin_get_density_total(ALL_ION_POSITIVE=val)
    get_total_positive_ion_density = val
  end function get_total_positive_ion_density

  double precision function get_total_negative_ion_density()
    double precision :: val
    call ZDPlasKin_get_density_total(ALL_ION_NEGATIVE=val)
    get_total_negative_ion_density = val
  end function get_total_negative_ion_density

end program test_2reac
