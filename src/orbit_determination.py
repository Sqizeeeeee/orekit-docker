# orbit_determination.py
import sys
import os
import glob
import jpype
from jpype import startJVM, getDefaultJVMPath
from datetime import datetime

# Находим JAR файл Orekit
orekit_jars = glob.glob('/usr/local/lib/python*/site-packages/**/*.jar', recursive=True)
if not orekit_jars:
    raise FileNotFoundError("Orekit JAR file not found")

classpath = ':'.join(orekit_jars)

# Запускаем JVM
if not jpype.isJVMStarted():
    startJVM(getDefaultJVMPath(), f"-Djava.class.path={classpath}")

# Импортируем классы Java ПОСЛЕ запуска JVM
import jpype.imports
from org.orekit.data import DataContext, DirectoryCrawler
from java.io import File

# Указываем путь к данным
orekit_data_dir = os.environ.get('OREKIT_DATA', '/app/orekit-data')

# Проверяем существование директории
if not os.path.exists(orekit_data_dir):
    raise FileNotFoundError(f"Orekit data directory not found: {orekit_data_dir}")

# Настраиваем источник данных
data_context = DataContext.getDefault()
data_manager = data_context.getDataProvidersManager()
data_manager.clearProviders()
crawler = DirectoryCrawler(File(orekit_data_dir))
data_manager.addProvider(crawler)

# Импортируем необходимые классы Orekit
from org.orekit.time import TimeScalesFactory, AbsoluteDate, DateTimeComponents
from org.orekit.frames import FramesFactory, TopocentricFrame
from org.orekit.bodies import OneAxisEllipsoid, GeodeticPoint
from org.orekit.utils import IERSConventions, Constants, PVCoordinates
from org.orekit.orbits import OrbitType, PositionAngleType, KeplerianOrbit, CartesianOrbit
from org.orekit.propagation.analytical import KeplerianPropagator
from org.orekit.propagation.conversion import NumericalPropagatorBuilder, DormandPrince853IntegratorBuilder
from org.orekit.estimation.measurements import AngularRaDec, ObservableSatellite, GroundStation
from org.orekit.estimation.leastsquares import BatchLSEstimator
from org.orekit.forces.gravity.potential import GravityFieldFactory
from org.orekit.forces.gravity import HolmesFeatherstoneAttractionModel, NewtonianAttraction
from org.orekit.orbits import PositionAngleType
from org.orekit.estimation.iod import IodGooding
from org.hipparchus.geometry.euclidean.threed import Vector3D, Line
from org.hipparchus.optim.nonlinear.vector.leastsquares import GaussNewtonOptimizer
from org.hipparchus.linear import QRDecomposer

from java.util import ArrayList
import math

class Observation:
    """Класс для хранения наблюдения"""
    def __init__(self, obs_time, ra_deg, dec_deg, rms_ra=0.0, rms_dec=0.0, station="", catalog=""):
        self.obs_time = obs_time  # ISO 8601 string
        self.ra_deg = ra_deg      # Right Ascension в градусах
        self.dec_deg = dec_deg    # Declination в градусах
        self.rms_ra = rms_ra      # RMS в угловых секундах
        self.rms_dec = rms_dec
        self.station = station
        self.catalog = catalog

class OrbitElements:
    """Класс для хранения орбитальных элементов"""
    def __init__(self, a_au, e, i_deg, omega_deg, big_omega_deg, m_deg, epoch):
        self.a_au = a_au              # большая полуось в а.е.
        self.e = e                    # эксцентриситет
        self.i_deg = i_deg            # наклон в градусах
        self.omega_deg = omega_deg    # аргумент перигелия в градусах
        self.big_omega_deg = big_omega_deg  # долгота восх. узла в градусах
        self.m_deg = m_deg            # средняя аномалия в градусах
        self.epoch = epoch            # ISO 8601 string

    def __str__(self):
        return f"""Orbit Elements:
  a = {self.a_au:.6f} AU
  e = {self.e:.6f}
  i = {self.i_deg:.6f}°
  ω = {self.omega_deg:.6f}°
  Ω = {self.big_omega_deg:.6f}°
  M = {self.m_deg:.6f}°
  epoch = {self.epoch}"""


def parse_iso_time(iso_string_or_date):
    """Конвертирует ISO 8601 строку или AbsoluteDate в AbsoluteDate"""
    # Если уже AbsoluteDate, возвращаем как есть
    if isinstance(iso_string_or_date, AbsoluteDate):
        return iso_string_or_date
    
    # Иначе парсим строку
    utc = TimeScalesFactory.getUTC()
    # Парсим ISO формат: 2024-12-15T12:30:45.123Z
    iso_string = str(iso_string_or_date)
    dt = datetime.fromisoformat(iso_string.replace('Z', '+00:00'))
    return AbsoluteDate(dt.year, dt.month, dt.day, 
                       dt.hour, dt.minute, float(dt.second + dt.microsecond/1e6), 
                       utc)


def ra_dec_to_direction(ra_deg, dec_deg):
    """Конвертирует RA/Dec в единичный вектор направления"""
    ra_rad = math.radians(ra_deg)
    dec_rad = math.radians(dec_deg)
    
    x = math.cos(dec_rad) * math.cos(ra_rad)
    y = math.cos(dec_rad) * math.sin(ra_rad)
    z = math.sin(dec_rad)
    
    return Vector3D(x, y, z)


def angles_only_iod_gooding(observations, observer_position):
    """
    Использует метод Gooding для определения орбиты по трем угловым наблюдениям.
    Это встроенный метод Orekit для angles-only IOD.
    
    Args:
        observations: список объектов Observation (минимум 3)
        observer_position: позиция наблюдателя (GeodeticPoint)
    
    Returns:
        OrbitElements
    """
    if len(observations) < 3:
        raise ValueError("Необходимо минимум 3 наблюдения")
    
    utc = TimeScalesFactory.getUTC()
    earth = OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
                            Constants.WGS84_EARTH_FLATTENING,
                            FramesFactory.getITRF(IERSConventions.IERS_2010, True))
    
    inertial_frame = FramesFactory.getEME2000()
    mu = Constants.EGM96_EARTH_MU
    
    # Используем первые 3 наблюдения
    obs = observations[:3]
    
    # Создаем topocentric frame для наблюдателя
    topo_frame = TopocentricFrame(earth, observer_position, "observer")
    station = GroundStation(topo_frame)
    satellite = ObservableSatellite(0)
    
    # Получаем даты и создаем AngularRaDec measurements
    dates = [parse_iso_time(o.obs_time) for o in obs]
    measurements = []
    
    for i, o in enumerate(obs):
        date = dates[i]
        ra_rad = math.radians(o.ra_deg)
        dec_rad = math.radians(o.dec_deg)
        
        sigma_ra = math.radians(o.rms_ra / 3600.0) if o.rms_ra > 0 else math.radians(1.0 / 3600.0)
        sigma_dec = math.radians(o.rms_dec / 3600.0) if o.rms_dec > 0 else math.radians(1.0 / 3600.0)
        
        measurement = AngularRaDec(station, inertial_frame, date,
                                   [ra_rad, dec_rad],
                                   [sigma_ra, sigma_dec],
                                   [1.0, 1.0],
                                   satellite)
        measurements.append(measurement)
    
    # Используем Gooding IOD
    iod = IodGooding(mu)
    
    try:
        # Estimate orbit using AngularRaDec measurements
        estimated_orbit = iod.estimate(
            inertial_frame,
            measurements[0],
            measurements[1],
            measurements[2]
        )
        
        # Конвертируем в Keplerian
        keplerian_orbit = KeplerianOrbit(estimated_orbit)
        
        # Конвертируем в OrbitElements
        a_au = keplerian_orbit.getA() / Constants.IAU_2012_ASTRONOMICAL_UNIT
        e = keplerian_orbit.getE()
        i_deg = math.degrees(keplerian_orbit.getI())
        omega_deg = math.degrees(keplerian_orbit.getPerigeeArgument())
        big_omega_deg = math.degrees(keplerian_orbit.getRightAscensionOfAscendingNode())
        m_deg = math.degrees(keplerian_orbit.getMeanAnomaly())
        epoch = keplerian_orbit.getDate().toString()
        
        print(f"✓ Gooding IOD успешно завершен")
        
        return OrbitElements(a_au, e, i_deg, omega_deg, big_omega_deg, m_deg, epoch)
        
    except Exception as e:
        print(f"Gooding IOD не сошелся, используем fallback метод: {e}")
        # Если Gooding не работает, возвращаемся к нашему методу
        return angles_only_iod_laplace(observations, observer_position)


def angles_only_iod_batch_ls(observations, observer_position):
    """
    Batch Least-Squares метод для определения орбиты по углам (RA/Dec).
    Использует полноценный Orekit BatchLSEstimator для высокой точности.
    
    Args:
        observations: список объектов Observation (минимум 3, лучше 5+)
        observer_position: позиция наблюдателя (GeodeticPoint)
    
    Returns:
        OrbitElements
    """
    if len(observations) < 3:
        raise ValueError("Необходимо минимум 3 наблюдения")
    
    utc = TimeScalesFactory.getUTC()
    earth = OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
                            Constants.WGS84_EARTH_FLATTENING,
                            FramesFactory.getITRF(IERSConventions.IERS_2010, True))
    
    inertial_frame = FramesFactory.getEME2000()
    mu = Constants.EGM96_EARTH_MU
    
    # Создаем ground station
    topo_frame = TopocentricFrame(earth, observer_position, "observer")
    station = GroundStation(topo_frame)
    
    # ObservableSatellite для measurements
    satellite = ObservableSatellite(0)
    
    # Создаем начальное приближение орбиты
    # Используем первое и среднее наблюдение для лучшей оценки
    first_obs = observations[0]
    middle_obs = observations[len(observations)//2]
    last_obs = observations[-1]
    
    date_initial = parse_iso_time(middle_obs.obs_time)
    
    # Получаем направления наблюдений
    dir_first = ra_dec_to_direction(first_obs.ra_deg, first_obs.dec_deg)
    dir_middle = ra_dec_to_direction(middle_obs.ra_deg, middle_obs.dec_deg)
    dir_last = ra_dec_to_direction(last_obs.ra_deg, last_obs.dec_deg)
    
    # Позиция наблюдателя для среднего момента
    transform = topo_frame.getTransformTo(inertial_frame, date_initial)
    obs_pos = transform.transformPosition(Vector3D.ZERO)
    
    # Оцениваем расстояние: используем типичную LEO орбиту
    # Пробуем разные высоты и выбираем более реалистичную
    estimated_range = 7.0e6  # 7000 км (примерная высота LEO)
    
    # Позиция спутника = направление * расстояние + позиция наблюдателя
    sat_pos = dir_middle.scalarMultiply(estimated_range).add(obs_pos)
    
    # Оцениваем скорость по изменению направления
    date_first = parse_iso_time(first_obs.obs_time)
    date_last = parse_iso_time(last_obs.obs_time)
    dt = date_last.durationFrom(date_first)
    
    # Позиции в первый и последний момент
    transform_first = topo_frame.getTransformTo(inertial_frame, date_first)
    obs_pos_first = transform_first.transformPosition(Vector3D.ZERO)
    sat_pos_first = dir_first.scalarMultiply(estimated_range).add(obs_pos_first)
    
    transform_last = topo_frame.getTransformTo(inertial_frame, date_last)
    obs_pos_last = transform_last.transformPosition(Vector3D.ZERO)
    sat_pos_last = dir_last.scalarMultiply(estimated_range).add(obs_pos_last)
    
    # Грубая оценка скорости
    sat_vel = sat_pos_last.subtract(sat_pos_first).scalarMultiply(1.0 / dt)
    
    # Создаем начальную орбиту в Cartesian (более стабильно для estimation)
    pv_init = PVCoordinates(sat_pos, sat_vel)
    initial_orbit = CartesianOrbit(pv_init, inertial_frame, date_initial, mu)
    
    # Создаем propagator builder
    min_step = 0.001
    max_step = 300.0
    dP = 1.0
    integrator_builder = DormandPrince853IntegratorBuilder(min_step, max_step, dP)
    
    propagator_builder = NumericalPropagatorBuilder(
        initial_orbit,
        integrator_builder,
        PositionAngleType.TRUE,
        dP
    )
    
    # Добавляем гравитацию Земли (упрощенная модель)
    propagator_builder.setMass(1000.0)  # 1000 кг
    
    # Добавляем force model - гравитационное поле
    gravity_provider = GravityFieldFactory.getNormalizedProvider(4, 4)
    gravity = HolmesFeatherstoneAttractionModel(earth.getBodyFrame(), gravity_provider)
    propagator_builder.addForceModel(gravity)
    
    # Создаем estimator
    optimizer = GaussNewtonOptimizer(QRDecomposer(1.0e-11), True)
    estimator = BatchLSEstimator(optimizer, propagator_builder)
    estimator.setParametersConvergenceThreshold(1.0e-2)
    estimator.setMaxIterations(50)
    estimator.setMaxEvaluations(100)
    
    # Добавляем measurements (RA/Dec наблюдения)
    for obs in observations:
        date = parse_iso_time(obs.obs_time)
        ra_rad = math.radians(obs.ra_deg)
        dec_rad = math.radians(obs.dec_deg)
        
        # Sigma в радианах (переводим из угловых секунд)
        sigma_ra = math.radians(obs.rms_ra / 3600.0) if obs.rms_ra > 0 else math.radians(1.0 / 3600.0)
        sigma_dec = math.radians(obs.rms_dec / 3600.0) if obs.rms_dec > 0 else math.radians(1.0 / 3600.0)
        
        # Создаем AngularRaDec measurement
        measurement = AngularRaDec(station, inertial_frame, date, 
                                   [ra_rad, dec_rad],
                                   [sigma_ra, sigma_dec],
                                   [1.0, 1.0],
                                   satellite)
        estimator.addMeasurement(measurement)
    
    # Запускаем оценку
    print(f"Запуск batch least-squares с {len(observations)} наблюдениями...")
    estimated = estimator.estimate()
    
    # Получаем оцененную орбиту
    estimated_orbit = estimated[0].getInitialState().getOrbit()
    
    # Конвертируем в Keplerian
    keplerian_orbit = KeplerianOrbit(estimated_orbit)
    
    # Конвертируем в OrbitElements
    a_au = keplerian_orbit.getA() / Constants.IAU_2012_ASTRONOMICAL_UNIT
    e = keplerian_orbit.getE()
    i_deg = math.degrees(keplerian_orbit.getI())
    omega_deg = math.degrees(keplerian_orbit.getPerigeeArgument())
    big_omega_deg = math.degrees(keplerian_orbit.getRightAscensionOfAscendingNode())
    m_deg = math.degrees(keplerian_orbit.getMeanAnomaly())
    epoch = keplerian_orbit.getDate().toString()
    
    # Выводим статистику
    print(f"Сходимость достигнута за {estimated[0].getIterations()} итераций")
    print(f"Число оценок: {estimated[0].getEvaluations()}")
    print(f"RMS остатков: {estimated[0].getRMS():.6f}")
    
    return OrbitElements(a_au, e, i_deg, omega_deg, big_omega_deg, m_deg, epoch)


def angles_only_iod_laplace(observations, observer_position):
    """
    Метод Лапласа для определения орбиты по углам (RA/Dec).
    Требует минимум 3 наблюдения.
    
    Args:
        observations: список объектов Observation
        observer_position: позиция наблюдателя (GeodeticPoint)
    
    Returns:
        OrbitElements
    """
    if len(observations) < 3:
        raise ValueError("Необходимо минимум 3 наблюдения")
    
    utc = TimeScalesFactory.getUTC()
    earth = OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
                            Constants.WGS84_EARTH_FLATTENING,
                            FramesFactory.getITRF(IERSConventions.IERS_2010, True))
    
    inertial_frame = FramesFactory.getEME2000()
    
    # Используем первые 3 наблюдения для метода Лапласа
    obs = observations[:3]
    
    # Конвертируем наблюдения
    dates = [parse_iso_time(o.obs_time) for o in obs]
    directions = [ra_dec_to_direction(o.ra_deg, o.dec_deg) for o in obs]
    
    # Позиция наблюдателя в инерциальной системе для каждого момента
    topo_frame = TopocentricFrame(earth, observer_position, "observer")
    observer_positions = []
    
    for date in dates:
        transform = topo_frame.getTransformTo(inertial_frame, date)
        obs_pv = transform.transformPVCoordinates(PVCoordinates.ZERO)
        observer_positions.append(obs_pv.getPosition())
    
    # Упрощенный метод Гиббса для трех векторов направления
    # Это приближенный метод, для точного IOD нужен полноценный BatchLSEstimator
    
    # Вычисляем временные интервалы
    tau1 = dates[0].durationFrom(dates[1])
    tau3 = dates[2].durationFrom(dates[1])
    tau = dates[2].durationFrom(dates[0])
    
    # Коэффициенты Лагранжа
    c1 = -tau3 / (tau * tau1)
    c2 = (tau3 - tau1) / (tau1 * tau3)
    c3 = tau1 / (tau * tau3)
    
    # Для простоты используем приближение: предполагаем расстояние до объекта
    # В реальности нужно итеративно решать
    # Здесь используем типичное расстояние LEO орбиты
    estimated_range = 7000000.0  # 7000 км
    
    # Вычисляем позицию в центральный момент
    r2 = directions[1].scalarMultiply(estimated_range).add(observer_positions[1])
    
    # Приближенная скорость (численная производная)
    r1 = directions[0].scalarMultiply(estimated_range).add(observer_positions[0])
    r3 = directions[2].scalarMultiply(estimated_range).add(observer_positions[2])
    
    v2 = r3.subtract(r1).scalarMultiply(1.0 / tau)
    
    # Создаем орбиту из позиции и скорости
    pv = PVCoordinates(r2, v2)
    mu = Constants.EGM96_EARTH_MU
    
    orbit = KeplerianOrbit(pv, inertial_frame, dates[1], mu)
    
    # Конвертируем в OrbitElements
    a_au = orbit.getA() / Constants.IAU_2012_ASTRONOMICAL_UNIT
    e = orbit.getE()
    i_deg = math.degrees(orbit.getI())
    omega_deg = math.degrees(orbit.getPerigeeArgument())
    big_omega_deg = math.degrees(orbit.getRightAscensionOfAscendingNode())
    m_deg = math.degrees(orbit.getMeanAnomaly())
    epoch = dates[1].toString()
    
    return OrbitElements(a_au, e, i_deg, omega_deg, big_omega_deg, m_deg, epoch)


def determine_orbit(observations, station_lat_deg=0.0, station_lon_deg=0.0, station_alt_m=0.0, method="gooding"):
    """
    Определяет орбиту из наблюдений.
    
    Args:
        observations: список объектов Observation (минимум 3, рекомендуется 5+)
        station_lat_deg: широта станции в градусах
        station_lon_deg: долгота станции в градусах
        station_alt_m: высота станции в метрах
        method: "gooding" (встроенный Orekit IOD), "batch_ls" (точный), "laplace" (быстрый)
    
    Returns:
        OrbitElements
    """
    observer_position = GeodeticPoint(math.radians(station_lat_deg),
                                     math.radians(station_lon_deg),
                                     station_alt_m)
    
    if method == "gooding":
        return angles_only_iod_gooding(observations, observer_position)
    elif method == "batch_ls":
        return angles_only_iod_batch_ls(observations, observer_position)
    else:
        return angles_only_iod_laplace(observations, observer_position)


# Пример использования
if __name__ == "__main__":
    print("Определение орбиты методом Batch Least-Squares\n")
    
    # Создаем тестовые наблюдения (например, для объекта на LEO орбите)
    # В реальности эти данные приходят из телескопа
    observations = [
        Observation("2024-12-15T12:00:00.000Z", 45.5, 28.3, 1.0, 1.0, "500", "Gaia2"),
        Observation("2024-12-15T12:05:00.000Z", 48.2, 29.1, 1.0, 1.0, "500", "Gaia2"),
        Observation("2024-12-15T12:10:00.000Z", 51.1, 29.8, 1.0, 1.0, "500", "Gaia2"),
        Observation("2024-12-15T12:15:00.000Z", 54.3, 30.2, 1.0, 1.0, "500", "Gaia2"),
        Observation("2024-12-15T12:20:00.000Z", 57.8, 30.4, 1.0, 1.0, "500", "Gaia2"),
    ]
    
    # Координаты станции наблюдения (например, где-то в Европе)
    station_lat = 48.0  # градусы
    station_lon = 11.0  # градусы
    station_alt = 500.0 # метры
    
    print("Входные наблюдения:")
    for i, obs in enumerate(observations, 1):
        print(f"  {i}. {obs.obs_time} - RA: {obs.ra_deg}°, Dec: {obs.dec_deg}°")
    
    print(f"\nСтанция: lat={station_lat}°, lon={station_lon}°, alt={station_alt}m\n")
    
    try:
        # Используем встроенный Gooding IOD метод Orekit
        elements = determine_orbit(observations, station_lat, station_lon, station_alt, method="gooding")
        print("\n" + str(elements))
        print("\n✓ Орбита успешно определена!")
    except Exception as e:
        print(f"Ошибка при определении орбиты: {e}")
        import traceback
        traceback.print_exc()
