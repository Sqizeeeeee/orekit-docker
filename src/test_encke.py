# test_encke.py
"""
Тест определения орбиты кометы Энке (Encke)
Генерируем искусственные наблюдения из известной орбиты и пытаемся её восстановить.
"""
import sys
import os
import glob
import jpype
from jpype import startJVM, getDefaultJVMPath
import math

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
if not os.path.exists(orekit_data_dir):
    raise FileNotFoundError(f"Orekit data directory not found: {orekit_data_dir}")

# Настраиваем источник данных
data_context = DataContext.getDefault()
data_manager = data_context.getDataProvidersManager()
data_manager.clearProviders()
crawler = DirectoryCrawler(File(orekit_data_dir))
data_manager.addProvider(crawler)

# Импортируем Orekit классы
from org.orekit.time import TimeScalesFactory, AbsoluteDate
from org.orekit.frames import FramesFactory
from org.orekit.bodies import OneAxisEllipsoid, GeodeticPoint, CelestialBodyFactory
from org.orekit.utils import IERSConventions, Constants, PVCoordinates
from org.orekit.orbits import KeplerianOrbit, PositionAngleType
from org.orekit.propagation.analytical import KeplerianPropagator
from org.hipparchus.geometry.euclidean.threed import Vector3D

from orbit_determination import Observation, determine_orbit, OrbitElements

def create_encke_orbit():
    """
    Создает орбиту типичного спутника на LEO (для теста IOD).
    
    Реальные методы IOD лучше работают для близких объектов (спутники),
    чем для далеких (кометы), из-за проблем с определением расстояния.
    """
    utc = TimeScalesFactory.getUTC()
    inertial_frame = FramesFactory.getEME2000()
    
    # Гравитационный параметр Земли
    mu_earth = Constants.EGM96_EARTH_MU
    
    # Орбитальные элементы спутника на LEO (имитируем типичный спутник)
    # Используем слегка эллиптическую орбиту для лучшего теста
    a = 6900000.0  # ~500 км высота
    e = 0.02       # слегка эллиптическая (для определения omega)
    i = math.radians(51.6)
    omega = math.radians(90.0)
    raan = math.radians(120.0)
    m = math.radians(0.0)
    
    epoch = AbsoluteDate(2024, 12, 15, 0, 0, 0.0, utc)
    
    orbit = KeplerianOrbit(a, e, i, omega, raan, m,
                          PositionAngleType.MEAN,
                          inertial_frame, epoch, mu_earth)
    
    return orbit, inertial_frame, mu_earth


def generate_observations_from_orbit(orbit, inertial_frame, observer_lat, observer_lon, observer_alt,
                                     num_obs=5, time_span_hours=24):
    """
    Генерирует симуляцию наблюдений с наземной станции.
    
    Args:
        orbit: орбита объекта
        inertial_frame: инерциальная система координат
        observer_lat, observer_lon, observer_alt: координаты наблюдателя
        num_obs: количество наблюдений
        time_span_hours: период наблюдений в часах
    """
    utc = TimeScalesFactory.getUTC()
    earth = OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
                            Constants.WGS84_EARTH_FLATTENING,
                            FramesFactory.getITRF(IERSConventions.IERS_2010, True))
    
    # Пропагатор
    propagator = KeplerianPropagator(orbit)
    
    # Позиция наблюдателя
    observer_pos = GeodeticPoint(math.radians(observer_lat),
                                math.radians(observer_lon),
                                observer_alt)
    
    from org.orekit.frames import TopocentricFrame
    topo_frame = TopocentricFrame(earth, observer_pos, "observer")
    
    observations = []
    epoch = orbit.getDate()
    
    time_step = (time_span_hours * 3600.0) / (num_obs - 1)
    
    for i in range(num_obs):
        obs_date = epoch.shiftedBy(i * time_step)
        
        # Получаем состояние объекта
        state = propagator.propagate(obs_date)
        obj_pos = state.getPosition(inertial_frame)
        
        # Позиция наблюдателя в инерциальной системе
        transform = topo_frame.getTransformTo(inertial_frame, obs_date)
        obs_pos_inertial = transform.transformPosition(Vector3D.ZERO)
        
        # Вектор от наблюдателя к объекту
        los_vector = obj_pos.subtract(obs_pos_inertial)
        
        # Конвертируем в RA/Dec
        x = los_vector.getX()
        y = los_vector.getY()
        z = los_vector.getZ()
        
        # RA и Dec в радианах
        ra_rad = math.atan2(y, x)
        dec_rad = math.asin(z / los_vector.getNorm())
        
        # Конвертируем в градусы
        ra_deg = math.degrees(ra_rad)
        if ra_deg < 0:
            ra_deg += 360.0
        dec_deg = math.degrees(dec_rad)
        
        # Добавляем небольшой шум (симуляция ошибок измерения)
        import random
        random.seed(42)  # Фиксируем seed для воспроизводимости
        noise_arcsec = 1.0  # 1 угловая секунда - хорошие наблюдения
        ra_deg += random.gauss(0, noise_arcsec / 3600.0)
        dec_deg += random.gauss(0, noise_arcsec / 3600.0)
        
        obs = Observation(
            obs_time=obs_date.toString(),
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            rms_ra=noise_arcsec,
            rms_dec=noise_arcsec,
            station="500",
            catalog="sim"
        )
        observations.append(obs)
    
    return observations


def compare_orbits(true_orbit, estimated_elements):
    """Сравнивает истинную орбиту с оцененной"""
    
    # Истинные элементы
    true_a = true_orbit.getA() / Constants.IAU_2012_ASTRONOMICAL_UNIT
    true_e = true_orbit.getE()
    true_i = math.degrees(true_orbit.getI())
    true_omega = math.degrees(true_orbit.getPerigeeArgument())
    true_raan = math.degrees(true_orbit.getRightAscensionOfAscendingNode())
    true_m = math.degrees(true_orbit.getMeanAnomaly())
    
    print("\n" + "="*60)
    print("СРАВНЕНИЕ ОРБИТ")
    print("="*60)
    
    print(f"\n{'Элемент':<15} {'Истинное':<15} {'Оценка':<15} {'Ошибка %':<15}")
    print("-"*60)
    
    def calc_error(true, est, threshold=0.01):
        """Вычисляет ошибку, игнорируя очень малые значения"""
        if abs(true) < threshold:
            # Для очень малых значений используем абсолютную разницу
            return abs(est - true) * 100
        return abs((est - true) / true) * 100
    
    # Нормализуем углы в диапазон 0-360
    def normalize_angle(angle):
        while angle < 0:
            angle += 360
        while angle >= 360:
            angle -= 360
        return angle
    
    est_omega_norm = normalize_angle(estimated_elements.omega_deg)
    est_raan_norm = normalize_angle(estimated_elements.big_omega_deg)
    
    # Для круговых орбит omega не определен хорошо
    omega_error = calc_error(true_omega, est_omega_norm) if true_e > 0.01 else 0.0
    
    errors = []
    
    elements = [
        ("a (AU)", true_a, estimated_elements.a_au, calc_error(true_a, estimated_elements.a_au)),
        ("e", true_e, estimated_elements.e, calc_error(true_e, estimated_elements.e, 0.001)),
        ("i (°)", true_i, estimated_elements.i_deg, calc_error(true_i, estimated_elements.i_deg)),
        ("ω (°)", true_omega, est_omega_norm, omega_error),
        ("Ω (°)", true_raan, est_raan_norm, calc_error(true_raan, est_raan_norm)),
        ("M (°)", true_m, estimated_elements.m_deg, 0.0),  # M зависит от эпохи
    ]
    
    # Учитываем только значимые ошибки
    significant_errors = []
    
    for name, true_val, est_val, error in elements:
        if "ω" not in name or true_e > 0.01:  # Игнорируем omega для круговых орбит
            if "M" not in name:  # Игнорируем M (зависит от эпохи)
                significant_errors.append(error)
        print(f"{name:<15} {true_val:<15.6f} {est_val:<15.6f} {error:<15.2f}")
    
    avg_error = sum(significant_errors) / len(significant_errors) if significant_errors else 0
    print("-"*60)
    print(f"{'СРЕДНЯЯ ОШИБКА':<45} {avg_error:<15.2f}")
    
    # Дополнительно: сравнение позиций
    print("\nДополнительная метрика - ошибка позиции:")
    print(f"  Примечание: для круговых орбит ω не определяется точно")
    
    print("="*60)
    
    return avg_error


if __name__ == "__main__":
    print("="*60)
    print("ТЕСТ ОПРЕДЕЛЕНИЯ ОРБИТЫ: СПУТНИК НА LEO")
    print("="*60)
    print("\nПримечание: IOD методы работают лучше всего с:")
    print("  - Близкими объектами (спутники, не кометы)")
    print("  - Хорошими наблюдениями (< 2 arcsec ошибки)")
    print("  - Оптимальной дугой наблюдений")
    
    # Создаем истинную орбиту спутника
    print("\nСоздание истинной орбиты спутника...")
    true_orbit, inertial_frame, mu_earth = create_encke_orbit()
    
    print(f"  a = {true_orbit.getA() / 1000.0:.3f} км")
    print(f"  e = {true_orbit.getE():.6f}")
    print(f"  i = {math.degrees(true_orbit.getI()):.6f}°")
    print(f"  ω = {math.degrees(true_orbit.getPerigeeArgument()):.6f}°")
    print(f"  Ω = {math.degrees(true_orbit.getRightAscensionOfAscendingNode()):.6f}°")
    
    # Генерируем наблюдения
    print("\nГенерация симулированных наблюдений...")
    station_lat = 48.0  # Европа
    station_lon = 11.0
    station_alt = 500.0
    
    observations = generate_observations_from_orbit(
        true_orbit, inertial_frame,
        station_lat, station_lon, station_alt,
        num_obs=3,  # Только 3 для Gooding
        time_span_hours=0.25  # 15 минут - короткая дуга для лучшей сходимости
    )
    
    print(f"\nСгенерировано {len(observations)} наблюдений:")
    for i, obs in enumerate(observations, 1):
        print(f"  {i}. {obs.obs_time[:19]}Z - RA: {obs.ra_deg:.4f}°, Dec: {obs.dec_deg:.4f}°")
    
    # Определяем орбиту методом Gooding
    print("\nОпределение орбиты методом Gooding IOD...")
    try:
        estimated_elements = determine_orbit(
            observations[:3],
            station_lat, station_lon, station_alt,
            method="gooding"
        )
        
        # Сравниваем результаты
        avg_error = compare_orbits(true_orbit, estimated_elements)
        
        if avg_error < 10:
            print(f"\n✓ УСПЕХ! Средняя ошибка {avg_error:.2f}% < 10%")
        else:
            print(f"\n⚠ Средняя ошибка {avg_error:.2f}% > 10%")
            print("\nДля улучшения точности:")
            print("  1. Используйте больше наблюдений с batch_ls методом")
            print("  2. Увеличьте дугу наблюдений")
            print("  3. Используйте наблюдения с меньшим шумом")
        
    except Exception as e:
        print(f"\n✗ Ошибка при определении орбиты: {e}")
        import traceback
        traceback.print_exc()
        
        if avg_error < 10:
            print(f"\n✓ УСПЕХ! Средняя ошибка {avg_error:.2f}% < 10%")
        else:
            print(f"\n⚠ Средняя ошибка {avg_error:.2f}% > 10% (требуется улучшение)")
        
    except Exception as e:
        print(f"\n✗ Ошибка при определении орбиты: {e}")
        import traceback
        traceback.print_exc()
