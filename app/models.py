from sqlalchemy import create_engine, Column, Integer, String, Boolean, Date
from sqlalchemy.ext.declarative import declarative_base
from sqlalchemy.orm import sessionmaker
import enum
import datetime

DATABASE_URL = "mssql+pyodbc://amc-admin:Pointpro1!@amc-server.database.windows.net/amc?driver=ODBC+Driver+18+for+SQL+Server"

engine = create_engine(DATABASE_URL)
SessionLocal = sessionmaker(autocommit=False, autoflush=False, bind=engine)
Base = declarative_base()

class UserRole(enum.Enum):
    ADMIN = "admin"
    USER = "user"

class User(Base):
    __tablename__ = "users"
    id = Column(Integer, primary_key=True, index=True)
    username = Column(String, unique=True, index=True)
    hashed_password = Column(String)
    is_admin = Column(Boolean, default=False)

# AMC_Executions Model
class AMC_Executions(Base):
    __tablename__ = "AMC_Executions"
    
    execution_id = Column(Integer, primary_key=True, index=True)
    id = Column(Integer, nullable=False)  # Foreign Key to User ID
    execution_date = Column(Date, default=datetime.date.today, nullable=False)

Base.metadata.create_all(bind=engine)