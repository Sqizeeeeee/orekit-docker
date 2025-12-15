# test_real_encke.py
"""
Тест определения орбиты кометы Энке по реальным данным из JPL Horizons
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

# Импортируем классы Java
import jpype.imports
from org.orekit.data import DataContext, DirectoryCrawler
from java.io import File

# Настраиваем Orekit
orekit_data_dir = os.environ.get('OREKIT_DATA', '/app/orekit-data')
if not os.path.exists(orekit_data_dir):
    raise FileNotFoundError(f"Orekit data directory not found: {orekit_data_dir}")

data_context = DataContext.getDefault()
data_manager = data_context.getDataProvidersManager()
data_manager.clearProviders()
crawler = DirectoryCrawler(File(orekit_data_dir))
data_manager.addProvider(crawler)

from orbit_determination import Observation, determine_orbit

# Реальные данные из JPL Horizons для кометы Энке
# Формат: Date, RA (hh mm ss.ss), Dec (dd mm ss.s)
jpl_data = """
2012-Feb-06 00:00     22 23 41.36 -09 18 15.1
2012-Feb-21 00:00     22 36 32.30 -07 55 58.1
2012-Mar-07 00:00     22 49 23.90 -06 31 04.4
2012-Mar-22 00:00     23 01 58.56 -05 05 27.4
2012-Apr-06 00:00     23 13 59.44 -03 41 04.9
"""

def parse_ra_hms(ra_str):
    """Конвертирует RA из HH MM SS.SS в градусы"""
    parts = ra_str.split()
    hours = float(parts[0])
    minutes = float(parts[1])
    seconds = float(parts[2])
    return (hours + minutes/60.0 + seconds/3600.0) * 15.0  # 15 deg/hour

def parse_dec_dms(dec_str):
    """Конвертирует Dec из +DD MM SS.S в градусы"""
    parts = dec_str.split()
    sign = 1.0 if parts[0][0] != '-' else -1.0
    degrees = abs(float(parts[0]))
    minutes = float(parts[1])
    seconds = float(parts[2])
    return sign * (degrees + minutes/60.0 + seconds/3600.0)

def parse_jpl_horizons(data_text):
    """Парсит данные из JPL Horizons"""
    observations = []
    
    for line in data_text.strip().split('\n'):
        if not line.strip():
            continue
            
        parts = line.split()
        
        # Дата: 2012-Feb-06
        date_str = parts[0]
        year, month_str, day = date_str.split('-')
        
        # Конвертируем месяц
        months = {'Jan': 1, 'Feb': 2, 'Mar': 3, 'Apr': 4, 'May': 5, 'Jun': 6,
                 'Jul': 7, 'Aug': 8, 'Sep': 9, 'Oct': 10, 'Nov': 11, 'Dec': 12}
        month = months[month_str]
        
        # Время всегда 00:00
        iso_time = f"{year}-{month:02d}-{day}T00:00:00.000Z"
        
        # RA: parts[2:5] = [22, 23, 41.36]
        ra_str = f"{parts[2]} {parts[3]} {parts[4]}"
        ra_deg = parse_ra_hms(ra_str)
        
        # Dec: parts[5:8] = [-09, 18, 15.1]
        dec_str = f"{parts[5]} {parts[6]} {parts[7]}"
        dec_deg = parse_dec_dms(dec_str)
        
        obs = Observation(
            obs_time=iso_time,
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            rms_ra=2.0,  # Предполагаем 2 arcsec точность
            rms_dec=2.0,
            station="geocentric",  # JPL дает геоцентрические координаты
            catalog="JPL_Horizons"
        )
        observations.append(obs)
    
    return observations

if __name__ == "__main__":
    print("="*70)
    print("ТЕСТ: РЕАЛЬНЫЕ ДАННЫЕ КОМЕТЫ ЭНКЕ ИЗ JPL HORIZONS")
    print("="*70)
    
    # Парсим наблюдения
    observations = parse_jpl_horizons(jpl_data)
    
    print(f"\nЗагружено {len(observations)} наблюдений:")
    for i, obs in enumerate(observations, 1):
        print(f"  {i}. {obs.obs_time} - RA: {obs.ra_deg:>8.4f}°, Dec: {obs.dec_deg:>8.4f}°")
    
    # Известные орбитальные элементы кометы Энке (для сравнения)
    print("\nИзвестные орбитальные элементы кометы Энке (эпоха 2012):")
    print("  a ≈ 2.21 AU")
    print("  e ≈ 0.848")
    print("  i ≈ 11.8°")
    
    # Попытка определения орбиты
    print("\n" + "="*70)
    print("ОПРЕДЕЛЕНИЕ ОРБИТЫ")
    print("="*70)
    
    # Используем координаты обсерватории (геоцентрические наблюдения от JPL)
    # Для упрощения используем центр Земли
    station_lat = 0.0
    station_lon = 0.0
    station_alt = 0.0
    
    print("\nПримечание: Комета находится очень далеко (~5 AU от Земли)")
    print("Angles-only IOD для комет требует:")
    print("  - Длительные дуги наблюдений (недели/месяцы)")
    print("  - Множественные станции для параллакса")
    print("  - Специальные методы для далеких объектов")
    
    print("\nПопытка 1: Gooding IOD (первые 3 наблюдения)...")
    try:
        elements_gooding = determine_orbit(
            observations[:3],
            station_lat, station_lon, station_alt,
            method="gooding"
        )
        print("\n✓ Результат Gooding IOD:")
        print(elements_gooding)
        
        # Сравнение с известными значениями
        error_a = abs(elements_gooding.a_au - 2.21) / 2.21 * 100
        error_e = abs(elements_gooding.e - 0.848) / 0.848 * 100
        error_i = abs(elements_gooding.i_deg - 11.8) / 11.8 * 100
        
        print(f"\nОшибки относительно известных значений:")
        print(f"  a: {error_a:.1f}%")
        print(f"  e: {error_e:.1f}%")
        print(f"  i: {error_i:.1f}%")
        
    except Exception as e:
        print(f"✗ Gooding не сработал: {e}")
    
    print("\n" + "="*70)
    print("\nВЫВОД:")
    print("Для точного определения орбиты кометы необходимо:")
    print("  1. Использовать специализированные методы (Gauss, Laplace)")
    print("  2. Наблюдения с длительной дугой (> 30 дней)")
    print("  3. Учитывать движение Земли вокруг Солнца (параллакс)")
    print("  4. Или использовать известную орбиту как начальное приближение")
    print("\nТекущая реализация оптимизирована для близких объектов (спутники).")
    print("="*70)
