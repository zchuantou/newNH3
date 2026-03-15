program test_2reac
  use ZDPlasKin

  implicit none

  double precision, parameter :: blzm_k = 1.380649d-23       ! J/K
  double precision, parameter :: q_element = 1.602176634d-19 ! C
  double precision, parameter :: feed_tolerance = 1.0d-12
  double precision, parameter :: tolerance = 1.0d-12

  ! ---------------------------------------------------------------------------
  ! 参数区：后续更换工况时，优先修改这一段
  ! 1. 进料组成：x_nh3 + x_h2 + x_n2 + x_fe 必须等于 1
  ! 2. 热力学状态：pressure 和 gas_t 决定理想气体总数密度
  ! 3. 放电参数：这里保留一套正式算例参数，不再保留测试模式切换
  ! 4. 电子初值：三角波从 E/N = 0 开始，因此默认采用固定种子电子
  ! ---------------------------------------------------------------------------

  ! NH3 裂解正式算例的进料组成
  double precision, parameter :: x_nh3 = 0.039d0
  double precision, parameter :: x_h2  = 0.001d0
  double precision, parameter :: x_n2  = 0.96d0
  double precision, parameter :: x_fe  = 0.0d0

  ! 气体状态参数
  double precision, parameter :: pressure = 101325.0d0 ! Pa
  double precision, parameter :: gas_t = 373.15d0       ! K
  double precision, parameter :: n_gas = pressure / (blzm_k * gas_t) * 1.0d-6 ! cm-3

  ! 放电参数：
  ! 这里保留论文时间框架下的正式默认值：
  ! 300 K, 1 bar, 98% N2 / 2% NH3, 3 kHz, 200 ns, 300 个脉冲, 30 Td 峰值
  double precision, parameter :: pulse_width = 200.0d-9
  double precision, parameter :: reduced_fieldyh = 10.0d0
  double precision, parameter :: reduced_field_peak = 120.0d0
  integer,          parameter :: frequency = 3000
  integer,          parameter :: ipulses = 300
  double precision, parameter :: dtime_on = 1.0d-10
  double precision, parameter :: dtime_off = 1.0d-8
  double precision, parameter :: atol_cfg = 1.0d-7
  double precision, parameter :: rtol_cfg = 1.0d-3
  ! BOLSIG+ 在每个新 E/N 点都可能触发一次新的玻尔兹曼求解。
  ! 原来的 1e-6 Td 阈值会让三角波上升段几乎每个时间步都重求解一次，
  ! 在当前 DLL 版本下容易在几十纳秒后触发访问冲突。
  ! 这里把场强更新阈值提高到 0.1 Td，把连续波形近似为足够细的阶梯波，
  ! 既保留脉冲轮廓，又显著减少对 BOLSIG+ DLL 的高频调用。
  double precision, parameter :: field_update_tol_td = 1.0d-1
  double precision, parameter :: epp = 0.4d0      ! 保留累计沉积能量诊断量
  double precision, parameter :: p_deposition = epp * dble(frequency) * 2.0d3 ! 保留旧公式，仅用于兼容初始化

  ! 电子初始密度模式：
  ! init_fixed 直接使用固定种子电子密度；
  ! init_from_power 保留旧代码中的功率反推写法，默认不启用
  integer,          parameter :: init_fixed = 0
  integer,          parameter :: init_from_power = 1
  integer,          parameter :: electron_init_mode = init_fixed
  double precision, parameter :: ne_init_fixed = 1.0d12 ! cm-3

  ! 放电相位、三角波分段和输出文件单元号
  integer,          parameter :: state_discharge = 0
  integer,          parameter :: state_afterglow = 1
  integer,          parameter :: segment_rise = 0
  integer,          parameter :: segment_fall = 1
  integer,          parameter :: segment_afterglow = 2
  integer,          parameter :: unit_fraction = 1
  integer,          parameter :: unit_diag = 2
  integer,          parameter :: unit_final = 3
  integer,          parameter :: n_optional_species = 7
  logical,          parameter :: enable_diag_output = .false.

  ! 物种索引、当前相位状态和可选输出标记
  integer :: i
  integer :: ie, in_atom, in2, in2a3, ih, ih2, inh, inh2, inh3
  integer :: ife, infe, ihfe, inhfe, inh2fe
  integer :: optional_idx(n_optional_species)
  integer :: phase_code, segment_code, step_count
  integer :: last_applied_phase, last_applied_segment
  logical :: optional_present(n_optional_species)
  logical, allocatable :: is_gas_neutral(:)
  logical :: first_field_update

  ! 初始电子密度、关键组分初值和约化电场变量
  double precision :: density_ini_elec
  double precision :: nh3_init_density, h2_init_density
  double precision :: reduced_field_now
  double precision :: reduced_field_target, last_applied_field

  ! 电子输运系数、实际电场和电子温度
  double precision :: mobility_n, mobility_n_now, mobility_si
  double precision :: electron_field_max, electron_field_now, electron_temperature_now

  ! 功率沉积、累计能量和当前电导率
  double precision :: p_dtcj_old, p_dtcj_now, e_dtcj, ec, sigma_now
  double precision :: ne, gas_neutral_density_now

  ! 时间推进变量和周期内局部时间
  double precision :: time, time_end, dtimeh, remaining_time
  double precision :: period, pulse_width_half
  double precision :: t_cycle_start, t_next_cycle, t_local, next_transition_local
  double precision :: pulse_time_ns

  ! 可选输出物种：如果机理中存在，就写入摘要文件
  ! 这些物种不参与主逻辑判断，只用于补充振动态/激发态信息
  character(species_length), parameter :: optional_targets(n_optional_species) = (/ &
       'H2(v1) ', 'H2(v2) ', 'H2(v3) ', 'N2(v1) ', 'N2(v2) ', 'N2(v3) ', 'N2(V4) ' /)

  write(*, '(/,A)') 'TEST CASE'

  call validate_feed_definition()

  call ZDPlasKin_init()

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
  call ZDPlasKin_get_species_index('FE', ife)
  call ZDPlasKin_get_species_index('NFE', infe)
  call ZDPlasKin_get_species_index('HFE', ihfe)
  call ZDPlasKin_get_species_index('NHFE', inhfe)
  call ZDPlasKin_get_species_index('NH2FE', inh2fe)
  call initialize_optional_species()
  call build_gas_neutral_mask()

  density(:) = 0.0d0
  call ZDPlasKin_set_conditions(GAS_TEMPERATURE = gas_t, REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_fieldyh)

  ! 初始条件假设：
  ! 1. 气相初始包含设定进料，其中 Fe 作为可配置气体组分输入
  ! 2. Fe 相关中间物种初值统一为 0
  ! 3. FE/NFE/HFE/NHFE/NH2FE 按当前机理物种名直接参与动力学
  call ZDPlasKin_set_density('NH3', x_nh3 * n_gas)
  call ZDPlasKin_set_density('H2', x_h2 * n_gas)
  call ZDPlasKin_set_density('N2', x_n2 * n_gas)
  call ZDPlasKin_set_density('FE', x_fe * n_gas)
  call ZDPlasKin_set_density('NFE', 0.0d0)
  call ZDPlasKin_set_density('HFE', 0.0d0)
  call ZDPlasKin_set_density('NHFE', 0.0d0)
  call ZDPlasKin_set_density('NH2FE', 0.0d0)
  call ZDPlasKin_set_density('e', ne_init_fixed)

  nh3_init_density = x_nh3 * n_gas
  h2_init_density = x_h2 * n_gas
  gas_neutral_density_now = get_gas_neutral_density()

  ! 设置 ODE 误差控制，并保留 QTplaskin 输出，便于后处理
  call ZDPlasKin_set_config(ATOL = atol_cfg, RTOL = rtol_cfg, QTPLASKIN_SAVE = .true.)
  allocate(qtplaskin_user_data(4), qtplaskin_user_names(4))
  ! 向 QTplaskin 额外写入几个用户诊断量：相位、累计能量、实际电场、功率
  qtplaskin_user_names(1) = 'phase'
  qtplaskin_user_names(2) = 'EC_mJcm3'
  qtplaskin_user_names(3) = 'E_Vpm'
  qtplaskin_user_names(4) = 'P_Wcm3'
  qtplaskin_user_data(:) = 0.0d0

  select case (electron_init_mode)
  case (init_fixed)
    density_ini_elec = ne_init_fixed
  case (init_from_power)
    ! 保留旧代码中的功率反推初始化，仅作兼容用途。
    ! 当前正式算例默认使用固定种子电子，因为三角波从 E/N = 0 起步。
    call ZDPlasKin_set_conditions(REDUCED_FREQUENCY = 0.0d0, REDUCED_FIELD = reduced_field_peak)
    electron_field_max = reduced_field_peak * gas_neutral_density_now * 1.0d6 * 1.0d-21
    call ZDPlasKin_get_conditions(ELEC_MOBILITY_N = mobility_n)

    ! 迁移率单位沿用旧代码换算，但 N 只取气相中性总数密度。
    ! 根据 ZDPlasKin 文档，ELEC_MOBILITY_N 的单位为 cm^-1 V^-1 s^-1。
    mobility_si = mobility_n * 100.0d0 / (gas_neutral_density_now * 1.0d6)

    if (.not. (mobility_si > 0.0d0)) then
      write(*, '(A)') 'ERROR: invalid ELEC_MOBILITY_N while initializing electrons from power.'
      stop 1
    end if
    density_ini_elec = p_deposition / (q_element * mobility_si * electron_field_max**2) * 1.0d-6
    if (.not. (density_ini_elec > 0.0d0)) then
      write(*, '(A)') 'ERROR: initial electron density from power is non-positive or undefined.'
      stop 1
    end if
  case default
    write(*, '(A,I3)') 'ERROR: unsupported electron_init_mode = ', electron_init_mode
    stop 1
  end select

  call ZDPlasKin_set_density('e', density_ini_elec)
  call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_fieldyh)

  ! 输出文件：
  ! out_fraction.dat  每个脉冲结束时的摘要量
  ! out_yanzheng.dat  时间推进过程中的诊断量
  ! out_final.dat     算例结束时的全物种密度
  open(unit = unit_fraction, file = 'out_fraction.dat', status = 'replace')
  open(unit = unit_final, file = 'out_final.dat', status = 'replace')
  if (enable_diag_output) open(unit = unit_diag, file = 'out_yanzheng.dat', status = 'replace')

  call write_fraction_header(unit_fraction)
  call write_final_header(unit_final)
  if (enable_diag_output) call write_diag_header(unit_diag)

  ! 打印本次算例的关键初始量，便于先核对工况和初始状态是否正确
  write(*, '(A,1PE12.4)') 'N_gas [cm-3] = ', n_gas
  write(*, '(A,1PE12.4)') 'N_neutral,0 [cm-3] = ', gas_neutral_density_now
  write(*, '(A,1PE12.4)') 'ne_init [cm-3] = ', density_ini_elec
  write(*, '(A,1PE12.4)') 'E/N peak [Td] = ', reduced_field_peak

  ! 主循环前的状态初始化：
  ! 这里把功率沉积、累计能量、全局时间、周期起止位置，以及“上一次已施加场强”的记录全部置到初始状态，
  ! 这样第一个脉冲会从 t=0、EC=0 开始推进，并保证第一次场强更新一定会真正调用 set_conditions
  p_dtcj_old = 0.0d0
  p_dtcj_now = 0.0d0
  ec = 0.0d0
  step_count = 0
  time = 0.0d0
  reduced_field_now = reduced_fieldyh
  electron_field_now = 0.0d0
  electron_temperature_now = 0.0d0
  period = 1.0d0 / dble(frequency)
  pulse_width_half = 0.5d0 * pulse_width
  t_cycle_start = 0.0d0
  t_next_cycle = period
  first_field_update = .true.
  last_applied_field = -1.0d0
  last_applied_phase = -1
  last_applied_segment = -1

  ! 显式维护周期起点和终点，避免直接 modulo(time, T) 带来的相位漂移
  do i = 1, ipulses
    time_end = t_next_cycle
    ec = 0.0d0
    p_dtcj_old = 0.0d0
    p_dtcj_now = 0.0d0

    do while (time < time_end - tolerance)
      ! 先根据当前周期内时间，判断相位、分段和目标 E/N
      t_local = max(time - t_cycle_start, 0.0d0)
      call get_waveform_state(t_local, phase_code, segment_code, reduced_field_target, next_transition_local)
      reduced_field_target = get_active_reduced_field(reduced_field_target)

      ! 按当前相位和下一个分段切换位置选择时间步
      dtimeh = get_step_size(phase_code, t_local, next_transition_local, time_end - time)
      if (dtimeh <= 0.0d0) exit

      ! 把当前相位、累计能量和电场信息传给 QTPlasKin 输出
      qtplaskin_user_data(1) = dble(phase_code)
      qtplaskin_user_data(2) = ec
      qtplaskin_user_data(3) = electron_field_now
      qtplaskin_user_data(4) = p_dtcj_now

      ! 三角 E/N(t) 是论文式 (3) 的工程近似：
      ! 这里直接给定时间波形，而不是严格闭环求解 E/N = (1/N)*sqrt(p(t)/sigma)。
      if (should_update_reduced_field(reduced_field_target, phase_code, segment_code)) then
        reduced_field_now = reduced_field_target
        call apply_reduced_field_condition(reduced_field_now, phase_code, segment_code)
      else
        reduced_field_now = last_applied_field
      end if

      gas_neutral_density_now = get_gas_neutral_density()
      electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21

      ! 推进一个时间步，时间由主程序显式累加
      call ZDPlasKin_timestep(time, dtimeh)
      time = time + dtimeh

      ! ZDPlasKin_timestep 内部已经刷新了电子输运量。
      ! 这里直接复用当前 ZDPlasKin_cfg，避免紧接着再触发一次多余的 BOLSIG 求解。
      mobility_n_now = ZDPlasKin_cfg(5)
      call ZDPlasKin_get_density('e', ne)
      gas_neutral_density_now = get_gas_neutral_density()

      mobility_si = mobility_n_now * 100.0d0 / (gas_neutral_density_now * 1.0d6)
      if (.not. (mobility_si >= 0.0d0)) then
        write(*, '(A)') 'ERROR: invalid ELEC_MOBILITY_N encountered during time integration.'
        stop 1
      end if

      ! E/N -> E 的换算只使用气相中性总数密度 N。
      ! 电子、离子和表面物种都不并入 N。
      electron_field_now = reduced_field_now * gas_neutral_density_now * 1.0d6 * 1.0d-21

      ! 功率密度公式对应论文式 (2)：dP/dV = J*E = sigma*E^2。
      ! 其中 sigma = e * n_e * mu_e。
      ! 这里的 p_dtcj_now 是由当前状态反算得到的诊断量，不是脉冲驱动输入。
      sigma_now = q_element * (ne * 1.0d6) * mobility_si
      p_dtcj_now = sigma_now * electron_field_now**2 * 1.0d-6
      e_dtcj = (p_dtcj_old + p_dtcj_now) * dtimeh * 0.5d0 * 1.0d3
      ec = ec + e_dtcj
      p_dtcj_old = p_dtcj_now

      ! 防止最后一步跨过本周期终点
      remaining_time = time_end - time
      if (remaining_time > 0.0d0 .and. dtimeh > remaining_time) then
        dtimeh = remaining_time
      end if

      ! 直接复用当前时间步后的电子温度，避免为了打印再额外查询一次输运量
      electron_temperature_now = ZDPlasKin_cfg(4)
      qtplaskin_user_data(1) = dble(phase_code)
      qtplaskin_user_data(2) = ec
      qtplaskin_user_data(3) = electron_field_now
      qtplaskin_user_data(4) = p_dtcj_now

      ! 逐步写出诊断量，便于检查脉冲波形、相位切换和输运响应
      if (enable_diag_output) then
        call write_diag_row(unit_diag, time, phase_code, reduced_field_now, electron_field_now, electron_temperature_now, p_dtcj_now, ec, dtimeh)
      end if
      step_count = step_count + 1
      if (mod(step_count, 100) == 0) then
        pulse_time_ns = max(time - t_cycle_start, 0.0d0) * 1.0d9
        write(*, '(1X,A,I6,A,1PE14.7,A,F10.3,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,1PE12.5,A,I1)') &
             'pulse=', i, ' t=', time, ' t_local[ns]=', pulse_time_ns, ' NH3=', density(inh3), ' H2=', density(ih2), &
             ' N2(A3)=', density(in2a3), ' X_NH3[%]=', get_nh3_conversion(), ' E/N=', reduced_field_now, &
             ' Te[K]=', electron_temperature_now, ' phase=', phase_code
      end if
    end do

    ! 每个脉冲结束后把状态切到余晖，并写一次脉冲级摘要
    phase_code = state_afterglow
    reduced_field_now = reduced_fieldyh
    electron_field_now = 0.0d0
    call write_fraction_row(unit_fraction, time, reduced_field_now, phase_code, electron_field_now, electron_temperature_now)
    if (i < ipulses) then
      ! 更新下一个周期的起点和终点
      t_cycle_start = t_next_cycle
      t_next_cycle = t_cycle_start + period
    end if
  end do

  ! 算例结束后再写一份完整终态，便于保存最终密度分布
  call write_final_row(unit_final, time, reduced_field_now)

  close(unit_fraction)
  close(unit_final)
  if (enable_diag_output) close(unit_diag)

contains

  ! ---------------------------------------------------------------------------
  ! 辅助过程区
  ! ---------------------------------------------------------------------------

  subroutine validate_feed_definition()
    ! 检查进料定义是否合理：
    ! 一方面要求 x_nh3 + x_h2 + x_n2 + x_fe 在容差内等于 1，
    ! 另一方面要求各组分摩尔分数都不能为负
    double precision :: feed_sum

    feed_sum = x_nh3 + x_h2 + x_n2 + x_fe
    if (abs(feed_sum - 1.0d0) > feed_tolerance) then
      write(*, '(A,1PE12.4)') 'ERROR: x_NH3 + x_H2 + x_N2 + x_Fe must equal 1. Current sum = ', feed_sum
      stop 1
    end if
    if (x_nh3 < 0.0d0 .or. x_h2 < 0.0d0 .or. x_n2 < 0.0d0 .or. x_fe < 0.0d0) then
      write(*, '(A)') 'ERROR: negative feed fraction is not allowed.'
      stop 1
    end if
  end subroutine validate_feed_definition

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

  subroutine build_gas_neutral_mask()
    ! 构造“气相中性物种”掩码
    ! 这里定义的 N 只排除电子和带电物种，
    ! FE 及其相关中性物种会和其余中性组分一起计入气体总数密度
    integer :: k
    character(species_length) :: species_name_norm

    if (allocated(is_gas_neutral)) deallocate(is_gas_neutral)
    allocate(is_gas_neutral(species_max))

    do k = 1, species_max
      species_name_norm = normalize_name(species_name(k))
      is_gas_neutral(k) = .true.

      if (trim(species_name_norm) == 'E') is_gas_neutral(k) = .false.
      if (index(species_name_norm, '+') > 0) is_gas_neutral(k) = .false.
      if (index(species_name_norm, '-') > 0) is_gas_neutral(k) = .false.
    end do
  end subroutine build_gas_neutral_mask

  double precision function get_gas_neutral_density()
    ! 只累加气相中性物种的数密度，作为 E/N 换算中的背景数密度
    integer :: k

    get_gas_neutral_density = 0.0d0
    do k = 1, species_max
      if (is_gas_neutral(k)) get_gas_neutral_density = get_gas_neutral_density + density(k)
    end do
  end function get_gas_neutral_density

  subroutine get_waveform_state(t_local_value, phase_value, segment_value, reduced_field_value, next_transition_value)
    ! 根据周期内局部时间，给出当前相位、所在分段和目标 E/N
    double precision, intent(in) :: t_local_value
    integer, intent(out) :: phase_value, segment_value
    double precision, intent(out) :: reduced_field_value, next_transition_value

    if (t_local_value < pulse_width_half - tolerance) then
      phase_value = state_discharge
      segment_value = segment_rise
      reduced_field_value = reduced_field_peak * max(t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width_half
    else if (t_local_value < pulse_width - tolerance) then
      phase_value = state_discharge
      segment_value = segment_fall
      reduced_field_value = reduced_field_peak * max(pulse_width - t_local_value, 0.0d0) / pulse_width_half
      next_transition_value = pulse_width
    else
      phase_value = state_afterglow
      segment_value = segment_afterglow
      reduced_field_value = reduced_fieldyh
      next_transition_value = period
    end if
  end subroutine get_waveform_state

  double precision function get_active_reduced_field(reduced_field_target_value)
    ! 只做物理范围裁剪，保证 E/N 落在允许范围内
    double precision, intent(in) :: reduced_field_target_value

    get_active_reduced_field = max(reduced_fieldyh, min(reduced_field_peak, reduced_field_target_value))
  end function get_active_reduced_field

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
    ! 只有相位真正跳变时才使用 SOFT_RESET，避免把它变成每步都触发的重置
    double precision, intent(in) :: reduced_field_value
    integer, intent(in) :: phase_value, segment_value
    logical :: use_soft_reset

    use_soft_reset = (.not. first_field_update) .and. (phase_value /= last_applied_phase)

    if (use_soft_reset) then
      call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_value, SOFT_RESET = .true.)
    else
      call ZDPlasKin_set_conditions(REDUCED_FIELD = reduced_field_value)
    end if

    first_field_update = .false.
    last_applied_field = reduced_field_value
    last_applied_phase = phase_value
    last_applied_segment = segment_value
  end subroutine apply_reduced_field_condition

  double precision function get_step_size(phase_value, t_local_value, next_transition_value, remaining_time_value)
    ! 放电段和余晖段使用不同步长，并保证不跨过下一个分段边界
    integer, intent(in) :: phase_value
    double precision, intent(in) :: t_local_value, next_transition_value, remaining_time_value

    if (phase_value == state_discharge) then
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
    write(iunit, '(1X,A)', advance = 'no') 'FE'
    write(iunit, '(1X,A)', advance = 'no') 'NFE'
    write(iunit, '(1X,A)', advance = 'no') 'HFE'
    write(iunit, '(1X,A)', advance = 'no') 'NHFE'
    write(iunit, '(1X,A)', advance = 'no') 'NH2FE'
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,A)', advance = 'no') trim(optional_targets(k))
    end do
    write(iunit, '(1X,A)', advance = 'no') 'pulse_end_NH3_conversion_pct'
    write(iunit, '(1X,A)') 'pulse_end_H2_net_generation'
  end subroutine write_fraction_header

  subroutine write_diag_header(iunit)
    ! 诊断文件表头：保留正式算例需要的最小诊断量
    integer, intent(in) :: iunit

    write(iunit, '(A)', advance = 'no') 'time_s'
    write(iunit, '(1X,A)', advance = 'no') 'phase'
    write(iunit, '(1X,A)', advance = 'no') 'E_over_N_Td'
    write(iunit, '(1X,A)', advance = 'no') 'E_field_Vpm'
    write(iunit, '(1X,A)', advance = 'no') 'Te_K'
    write(iunit, '(1X,A)', advance = 'no') 'power_Wpcm3'
    write(iunit, '(1X,A)', advance = 'no') 'EC_mJpcm3'
    write(iunit, '(1X,A)') 'dtime_s'
  end subroutine write_diag_header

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
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ife)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(infe)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(ihfe)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inhfe)
    write(iunit, '(1X,1PE16.8)', advance = 'no') density(inh2fe)
    do k = 1, n_optional_species
      if (optional_present(k)) write(iunit, '(1X,1PE16.8)', advance = 'no') density(optional_idx(k))
    end do
    write(iunit, '(1X,1PE16.8)', advance = 'no') get_nh3_conversion()
    write(iunit, '(1X,1PE16.8)') get_h2_net_generation()
  end subroutine write_fraction_row

  subroutine write_diag_row(iunit, time_value, phase_value, reduced_field_value, field_value, te_value, power_value, ec_value, dtime_value)
    ! 写入单步诊断信息，主要用于检查波形、相位和输运响应
    integer, intent(in) :: iunit, phase_value
    double precision, intent(in) :: time_value, reduced_field_value, field_value
    double precision, intent(in) :: te_value, power_value, ec_value, dtime_value

    write(iunit, '(1PE16.8)', advance = 'no') time_value
    write(iunit, '(1X,I2)', advance = 'no') phase_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') reduced_field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') field_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') te_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') power_value
    write(iunit, '(1X,1PE16.8)', advance = 'no') ec_value
    write(iunit, '(1X,1PE16.8)') dtime_value
  end subroutine write_diag_row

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

end program test_2reac
